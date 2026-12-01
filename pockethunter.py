import argparse
import json
import os
import uuid
from datetime import datetime
import logging
from logging.handlers import RotatingFileHandler
import shutil
import glob
import subprocess
import csv
import re
import tarfile
import math
from collections import Counter

# External libraries
import mdtraj as md
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import scipy.cluster.hierarchy as sch
from scipy.spatial.distance import cdist, hamming
from scipy.cluster.hierarchy import linkage, fcluster
from sklearn.cluster import DBSCAN
from sklearn.metrics import silhouette_score

# ==========================================
# Helpers / Shared Functions
# ==========================================

def setup_logging(log_file):
    """
    Configure and return a logger that writes to both console and file.
    Implements rotating file handler and timestamped log file names.
    """
    logger = logging.getLogger("pockethunter")
    logger.setLevel(logging.DEBUG)

    # Configure file handler with rotating capabilities
    file_handler = RotatingFileHandler(
        log_file,
        maxBytes=10*1024*1024,  # 10MB
        backupCount=5,
        encoding="utf-8"
    )
    file_handler.setLevel(logging.DEBUG)

    # Configure console handler
    console_handler = logging.StreamHandler()
    console_handler.setLevel(logging.INFO)

    # Format handlers
    formatter = logging.Formatter(
        "%(asctime)s - %(name)s - %(levelname)s - %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S"
    )
    file_handler.setFormatter(formatter)
    console_handler.setFormatter(formatter)

    # Add handlers to logger
    logger.addHandler(file_handler)
    logger.addHandler(console_handler)

    return logger

def get_config(output_dir, overwrite):
    """Generate configuration based on the specified output directory."""

    os.makedirs(output_dir, exist_ok=overwrite)

    # Timestamp for job ID
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    job_id = f"{timestamp}_{str(uuid.uuid4())[:4]}"

    logger = setup_logging(os.path.join(output_dir,f"log_{job_id}.log"))

    config = {'logger': logger}

    return config

# ==========================================
# Functions from process_predicted.py
# ==========================================

def extract_frame_number(filename):
    """Extracts the number before '.pdb' and after '_' from a filename."""
    match = re.search(r'_(\d+)\.pdb', filename)

    if match:
        return match.group(1)
    else:
        return None

def load_pdb_list(pdb_list_file):
    with open(pdb_list_file, 'r') as f:
        # Assuming each line in pdb_list.ds is a PDB file path
        pdb_files = [line.strip() for line in f.readlines()]
    return pdb_files

#: Columns of ``pockets.csv``, in order. The first five are historical. The
#: rest are P2Rank fields this function used to drop: ``score`` is P2Rank's
#: pocket (druggability) score, ``center_x/y/z`` the pocket centre. Both are
#: needed downstream -- to pick cluster representatives by score and to place
#: a docking box on a representative pocket -- and could not be recovered from
#: pockets.csv alone before.
POCKET_CSV_COLUMNS = ["File name", "Frame", "pocket_index", "probability", "residues",
                      "pocket_name", "score", "center_x", "center_y", "center_z"]

#: P2Rank writes its prediction CSVs with space-padded column names
#: ("  rank", " probability", ...). Map our column name -> its name there.
_P2RANK_FIELDS = {"pocket_index": "  rank", "probability": " probability",
                  "residues": " residue_ids", "pocket_name": "name", "score": " score",
                  "center_x": " center_x", "center_y": " center_y", "center_z": " center_z"}


def _p2rank_value(row, column):
    """Value of *column* in a P2Rank predictions row, tolerating unpadded headers."""
    key = _P2RANK_FIELDS[column]
    if key in row:
        return row[key]
    # Fall back to a whitespace-insensitive lookup: P2Rank's padding has
    # changed between releases, and a KeyError here would lose the whole run.
    stripped = key.strip()
    for k, v in row.items():
        if k is not None and k.strip() == stripped:
            return v
    return ""


def merge_to_csv(outfolder, config):
    logger = config['logger']

    # Define the output CSV filename
    csv_filename = os.path.join(outfolder, "pockets.csv")

    # Ensure the directory exists
    os.makedirs(os.path.dirname(csv_filename), exist_ok=True)

    logger.info('Compiling pocket predictions into summary csv files.')
    # Open CSV file for writing
    with open(csv_filename, "w", newline="") as csvfile:
        csvwriter = csv.writer(csvfile)

        # Write header
        csvwriter.writerow(POCKET_CSV_COLUMNS)

        # Get a list of all prediction files in the output folder.
        p2rank_output_folder = os.path.join(outfolder, 'p2rank_output')
        prediction_list = glob.glob(p2rank_output_folder+'/*.pdb_predictions.csv')

        # Iterate through PDB files
        for predictions_file in prediction_list:

            # Skip if predictions file doesn't exist
            if not os.path.exists(predictions_file):
                logger.info(f"Predictions file {predictions_file} not found. Skipping.")
                continue

            # Extract the frame number from the PDB file name
            frame_number = extract_frame_number(os.path.basename(predictions_file))
            if not frame_number:
                logger.info(f"Frame number not found for {predictions_file}. Skipping.")
                continue

            # Open predictions CSV file
            with open(predictions_file, 'r') as pred_file:
                reader = csv.DictReader(pred_file)
                for row in reader:
                    full_name = os.path.basename(predictions_file)[:-4]  # Get the PDB file name as the File name

                    # Write data to the CSV file
                    csvwriter.writerow([full_name, frame_number]
                                       + [_p2rank_value(row, c) for c in POCKET_CSV_COLUMNS[2:]])
    return csv_filename

# ==========================================
# Functions from extract_predict.py
# ==========================================

def xtc_to_pdb_conversion(xtc_file, topology, stride, outfolder, overwrite, config):
    """Extract frames from XTC file to a series of PDB files."""
    try:
        logger = config['logger']
        logger.info(f"Starting XTC to PDB extraction for {xtc_file}")
        traj = md.load_xtc(xtc_file, topology, stride=stride)

        total_frames = len(traj)
        logger.info(f"Total frames to extract: {total_frames}")

        # Calculate progress reporting intervals (every 10%)
        progress_interval = max(1, total_frames // 10)

        # Ensure output directory exists
        os.makedirs(outfolder, exist_ok=True)
        pdb_files = []
        for i, frame in enumerate(traj):
            # md.load_xtc(..., stride=stride) has already applied the stride:
            # element i of traj is original (unstrided) frame i*stride. Do not
            # add 1 here -- that would label each extracted structure with the
            # frame *after* the one it was actually cut from (e.g. the
            # structure from original frame 0 would be named "_10.pdb" at
            # stride=10), which is silently wrong rather than out of range.
            original_frame_index = i*stride
            pdb_file = os.path.join(outfolder, f"{os.path.splitext(os.path.basename(xtc_file))[0]}_{original_frame_index}.pdb")
            frame.save_pdb(pdb_file)
            pdb_files.append(pdb_file)
            # Log progress every 10%
            if (i + 1) % progress_interval == 0 or (i + 1) == total_frames:
                progress_percent = ((i + 1) / total_frames) * 100
                logger.info(f"Extraction progress: {i + 1}/{total_frames} frames ({progress_percent:.1f}%)")

        logger.info(f"Extraction completed successfully. Saved {len(pdb_files)} PDB files.")
        return pdb_files
    except Exception as e:
        logger.error(f"Error during XTC to PDB extraction: {str(e)}")
        raise

def write_pdb_list(pdb_dir, output_file, config):
    try:
        """Write a list of PDB file paths relative to pdb_dir to a file."""
        logger = config['logger']
        logger.info(f"Starting PDB list creation for directory {pdb_dir}")

        pdb_list = glob.glob(os.path.join(pdb_dir, '*.pdb'))
        if not pdb_list:
            logger.warning(f"No PDB files found in {pdb_dir}")
            return None

        with open(output_file, 'w') as f:
            for pdb_file in pdb_list:
                rel_path = os.path.basename(pdb_file)
                f.write(rel_path + '\n')
                logger.debug(f"Added {rel_path} to PDB list")

        logger.info(f"PDB list written to {output_file} containing {len(pdb_list)} files")
        return output_file

    except Exception as e:
        logger.error(f"Error during PDB list creation: {str(e)}")
        raise

def compress_folder(infolder, output_filename, config):
    logger = config['logger']
    logger.info(f"Compressing folder: {infolder} to {output_filename}")
    with tarfile.open(output_filename, "w:gz") as tar:
        tar.add(infolder, arcname=os.path.basename(infolder))

    # Delete infolder
    logger.info(f"Deleting folder: {infolder}")
    shutil.rmtree(infolder)
    logger.info(f"Compression completed successfully.")

def extract_folder(archive_path, destination_path, config):
    """
    Extracts a folder from a tar.gz archive to a specified destination.

    Args:
        archive_path (str): The path to the tar.gz archive.
        destination_path (str): The path to the destination directory.
        config (dict): A configuration dictionary containing a logger.
    """
    logger = config['logger']
    logger.info(f"Extracting folder from: {archive_path} to {destination_path}")

    try:
        with tarfile.open(archive_path, "r:gz") as tar:
            # Get the top-level folder name from the archive.
            top_level_folder = tar.getnames()[0].split('/')[0]

            # Extract the entire archive to the destination.
            tar.extractall(path=destination_path)

            # Move the extracted top-level folder to the destination.
            extracted_folder_path = os.path.join(destination_path, top_level_folder)
            final_destination = os.path.join(destination_path, os.path.basename(top_level_folder))

            if extracted_folder_path != final_destination: # only move if they are different.
              shutil.move(extracted_folder_path, final_destination)

        logger.info(f"Extraction completed successfully to: {final_destination}")

    except FileNotFoundError:
        logger.error(f"Error: Archive not found at {archive_path}")
    except tarfile.ReadError:
        logger.error(f"Error: Invalid tar.gz archive at {archive_path}")
    except Exception as e:
        logger.error(f"An unexpected error occurred: {e}")

def p2rank_executable():
    """
    Path of the ``prank`` launcher.

    ``$P2RANK`` wins if it is set, so an installation outside the repository
    (a system package, or a read-only container image) can be used without
    editing the source. Otherwise the copy ``first_setup.sh`` puts in
    ``tools/p2rank/`` is used.
    """
    env = os.environ.get('P2RANK')
    if env:
        return env
    dir_path = os.path.dirname(os.path.realpath(__file__))
    return os.path.join(dir_path, 'tools', 'p2rank', 'prank')


def run_p2rank(pdb_list_file, output_dir, numthreads, novis, compress, overwrite, config,
               p2rank_config=None):
    """Run P2Rank with the specified list of PDB files."""
    try:
        logger = config['logger']
        logger.info(f"Starting P2Rank with {numthreads} threads")
        p2rank_output_dir = os.path.join(output_dir, 'p2rank_output')
        os.makedirs(p2rank_output_dir, exist_ok=overwrite)

        # No shell: a path containing a space or a shell metacharacter would
        # otherwise be split or interpreted, and `shell=True` also hid the
        # exit status behind the shell's.
        command = [p2rank_executable(), 'predict', pdb_list_file,
                   '-o', p2rank_output_dir, '-threads', str(numthreads)]
        if p2rank_config:
            command += ['-c', p2rank_config]
        if novis == True:
            command += ['-visualizations', '0']
        logger.info(f"Executing command: {' '.join(command)}")

        # P2Rank's output goes to a log file rather than to /dev/null: a
        # failure here (missing java, unreadable PDB, no write permission)
        # used to leave nothing but an empty pockets.csv to diagnose it with.
        log_path = os.path.join(output_dir, 'p2rank.log')
        with open(log_path, 'w') as log_file:
            completed = subprocess.run(command, stdout=log_file,
                                       stderr=subprocess.STDOUT, check=False)
        if completed.returncode != 0:
            raise RuntimeError(
                f"P2Rank exited with status {completed.returncode}; "
                f"its output is in {log_path}")

        logger.info(f"P2Rank completed successfully. Output written to {output_dir}")

        # Compiling results into a CSV
        logger.info("Compiling pocket data into a CSV")
        merge_to_csv(output_dir, config)

        if compress:
            compress_folder(p2rank_output_dir, f"{p2rank_output_dir}.tar.gz", config)
            return f"{p2rank_output_dir}.tar.gz"
        else:
            return output_dir

    except Exception as e:
        logger.error(f"Error during P2Rank execution: {str(e)}")
        raise

# ==========================================
# Functions from cluster.py
# ==========================================

def resolve_min_samples(num_frames, min_cluster_frac=None, min_samples=None):
    """
    Minimum cluster size for DBSCAN, in pockets.

    A cluster is a binding site seen again and again across the ensemble, so
    the floor is expressed as a fraction of the number of conformations
    (frames), not of the number of pockets: with 1000 conformations and
    ``min_cluster_frac=0.10``, a site must be found in at least 100 of them.

    :param num_frames: Number of distinct conformations in the input.
    :param min_cluster_frac: Fraction of *num_frames* a cluster must reach.
    :param min_samples: Absolute floor; wins over *min_cluster_frac* if given.
    :return: ``min_samples`` for :class:`~sklearn.cluster.DBSCAN`, never below 2
        (DBSCAN with ``min_samples=1`` cannot label anything as noise).
    """
    if min_samples is not None:
        return max(2, int(min_samples))
    if min_cluster_frac is None:
        raise ValueError("one of min_cluster_frac or min_samples is required")
    if not 0 < min_cluster_frac <= 1:
        raise ValueError(f"min_cluster_frac must be in (0, 1], got {min_cluster_frac}")
    return max(2, math.ceil(num_frames * min_cluster_frac))


def dbscan_pockets(df, cols_2cluster, logger, min_cluster_frac=0.10, min_samples=None,
                   optimize_min_samples=False):
    """
    Cluster pockets with DBSCAN, sweeping ``eps`` by silhouette coefficient.

    ``min_samples`` is a *parameter*, not something to be optimised away:
    it is the minimum recurrence a binding site must show to be reported, so
    it belongs to the analysis design rather than to the fit. It defaults to
    10 % of the conformations. Passing ``optimize_min_samples=True`` restores
    the older behaviour of sweeping it between 0.5 % and 20 % and keeping
    whatever scored best, which makes the effective threshold differ from
    protein to protein.

    Both the clustering and the silhouette score use the Hamming metric. They
    disagreed before -- DBSCAN on Hamming, silhouette on Euclidean -- so the
    sweep was ranking models by a distance the clustering never used.

    :return: ``(best_model, best_silhouette, df)``; ``best_model`` is None when
        no setting produced two or more clusters.
    """
    best_silhouette = -1  # Initialize with a value lower than any possible silhouette score
    best_model = None

    num_cols = len(cols_2cluster)
    logger.info(f'Number of pocket-forming residues: {num_cols}')
    num_frames = len(np.unique(df['Frame'].values))

    # eps_range is defined based on a range of maximum similarity between pockets in the same cluster.
    eps_range = np.arange(start=1/num_cols, stop=10/num_cols, step=0.005)
    logger.info(f'Number of frames: {num_frames}')

    if optimize_min_samples:
        lo = resolve_min_samples(num_frames, 0.005 if num_frames > 100 else 0.02)
        hi = max(lo + 1, math.ceil(num_frames * 0.2))
        min_sample_range = [int(s) for s in np.arange(lo, hi, max(1, hi * 0.1))]
    else:
        min_sample_range = [resolve_min_samples(num_frames, min_cluster_frac, min_samples)]
    logger.info(f'min_samples candidates: {min_sample_range} '
                f'(min_cluster_frac={min_cluster_frac}, min_samples={min_samples})')

    df.pop('Frame')

    # More efficient search strategy
    optim_count = 1

    total_optim_count = len(eps_range) * len(min_sample_range)

    for eps in eps_range:
        for min_sample in min_sample_range:
            min_sample = int(min_sample)

            try:
                model = DBSCAN(eps=eps, min_samples=min_sample, n_jobs=-1, metric='hamming')
                labels = model.fit_predict(df[cols_2cluster])

                # Silhouette score requires at least 2 clusters
                n_clusters = len(set(labels)) - (1 if -1 in labels else 0) # account for noise points
                logger.info(f'Optimizing round {optim_count}/{total_optim_count} eps={eps} min_sample={min_sample} num_clusters={n_clusters}')
                if n_clusters >= 2:
                    # Same metric as the clustering itself (see docstring).
                    silhouette = silhouette_score(df[cols_2cluster], labels, metric='hamming')
                    #logger.info(f'Silhouette score: {silhouette}')

                    if silhouette > best_silhouette:
                        best_silhouette = silhouette
                        best_model = model
                        logger.info(best_silhouette)
            except Exception as e: # Catch potential errors (e.g., all points assigned to noise)
                logger.info(f"Error with eps={eps}, min_samples={min_sample}: {e}")

            optim_count += 1

    return best_model, best_silhouette, df


#: Kept for backward compatibility with callers of the old name. The signature
#: differs: the new function takes the cluster-size parameters explicitly.
def optimized_dbscan(df, cols_2cluster, logger):
    """Deprecated alias of :func:`dbscan_pockets` with the historical sweep."""
    return dbscan_pockets(df, cols_2cluster, logger, optimize_min_samples=True)

def get_cluster_medoids(data, labels, unique_residues):
    """
    Calculates medoids for each cluster and returns the corresponding rows from the original DataFrame.
    """
    medoid_indices = []
    for cluster_label in set(labels):
        if cluster_label!= -1:
            cluster_points = data[labels == cluster_label][unique_residues]
            # Removed.to_numpy() - hamming can handle Series directly
            distances = np.array([[hamming(point1, point2) for point2 in cluster_points.values] for point1 in cluster_points.values])
            medoid_index = np.argmin(distances.sum(axis=0))
            medoid_indices.append(cluster_points.index[medoid_index])
    return data.loc[medoid_indices]


#: The representatives :func:`get_cluster_representatives` picks per cluster.
#: ``geometric_center``, ``p2rank_score`` and ``boltzmann`` are the three a
#: cluster is summarised by; ``medoid`` is the Hamming medoid in
#: residue-membership space, reported as well because it is what earlier
#: versions of this tool returned.
REPRESENTATIVE_TYPES = ["geometric_center", "p2rank_score", "boltzmann", "medoid"]


def get_cluster_representatives(data, labels, unique_residues, weight_column=None,
                                score_column="score", logger=None):
    """
    Pick the representative pockets of every cluster.

    Three representatives per cluster, each answering a different question
    about the same binding site:

    * ``geometric_center`` - the pocket whose centre is closest to the mean
      of the cluster's pocket centres, i.e. the most typically *placed* one.
      Needs ``center_x/y/z``.
    * ``p2rank_score`` - the highest-scoring pocket in the cluster, i.e. the
      most druggable one. Needs *score_column* (P2Rank's ``score``; pass
      ``"probability"`` to rank by its ligandability probability instead).
    * ``boltzmann`` - the pocket of the cluster's most stable conformation.
      Needs *weight_column*: a per-pocket Boltzmann weight (larger = more
      stable), typically joined in from a conformational-ensemble analysis.
    * ``medoid`` - the Hamming medoid of the residue-membership vectors.

    A representative is skipped, with a warning, when the column it needs is
    missing or holds no usable value in that cluster; it is never silently
    replaced by another kind of pick.

    :param data: Pocket table, indexed per pocket, including the binary
        residue-membership columns.
    :param labels: Cluster label per row of *data* (``-1`` = noise).
    :param unique_residues: The residue-membership column names.
    :param weight_column: Column holding a Boltzmann weight, or None.
    :param score_column: Column holding the P2Rank score.
    :param logger: Optional logger for the skip warnings.
    :return: A copy of the selected rows with two extra columns, ``cluster``
        and ``representative_type``. A pocket picked for two reasons appears
        twice, once per reason.
    """
    def _numeric(frame, column):
        """Column of *frame* as floats, or None if it is absent/unusable."""
        if column is None or column not in frame.columns:
            return None
        values = pd.to_numeric(frame[column], errors='coerce')
        return None if values.isna().all() else values

    def _warn(message):
        if logger is not None:
            logger.warning(message)

    labels = np.asarray(labels)
    picks = []
    for cluster_label in sorted({int(l) for l in labels if l != -1}):
        members = data[labels == cluster_label]

        # --- the pocket nearest the cluster's geometric centre -------------
        coords = [_numeric(members, c) for c in ('center_x', 'center_y', 'center_z')]
        if all(c is not None for c in coords):
            xyz = np.column_stack([c.to_numpy(dtype=float) for c in coords])
            finite = np.isfinite(xyz).all(axis=1)
            if finite.any():
                centroid = xyz[finite].mean(axis=0)
                distances = np.full(len(members), np.inf)
                distances[finite] = np.linalg.norm(xyz[finite] - centroid, axis=1)
                picks.append((cluster_label, 'geometric_center',
                              members.index[int(np.argmin(distances))]))
            else:
                _warn(f'cluster {cluster_label}: no finite pocket centres, '
                      'skipping the geometric_center representative')
        else:
            _warn('pocket centres (center_x/center_y/center_z) are not in the input, '
                  'skipping the geometric_center representative')

        # --- the most druggable pocket -------------------------------------
        scores = _numeric(members, score_column)
        if scores is not None:
            picks.append((cluster_label, 'p2rank_score', scores.idxmax()))
        else:
            _warn(f'column {score_column!r} is not usable in the input, '
                  'skipping the p2rank_score representative')

        # --- the pocket of the most stable conformation ---------------------
        weights = _numeric(members, weight_column)
        if weights is not None:
            picks.append((cluster_label, 'boltzmann', weights.idxmax()))
        elif weight_column is None:
            _warn(f'cluster {cluster_label}: no Boltzmann weights given '
                  '(--boltzmann), skipping the boltzmann representative')
        else:
            _warn(f'column {weight_column!r} is not usable in the input, '
                  'skipping the boltzmann representative')

        # --- the Hamming medoid of the membership vectors -------------------
        vectors = members[unique_residues].to_numpy(dtype=float)
        if len(vectors):
            total = np.array([[hamming(a, b) for b in vectors] for a in vectors]).sum(axis=0)
            picks.append((cluster_label, 'medoid', members.index[int(np.argmin(total))]))

    if not picks:
        return data.iloc[0:0].assign(cluster=[], representative_type=[])

    representatives = data.loc[[index for _, _, index in picks]].copy()
    representatives['cluster'] = [cluster for cluster, _, _ in picks]
    representatives['representative_type'] = [kind for _, kind, _ in picks]
    return representatives

def hierarchical_clustering(data, method='ward', threshold=1.0):
    """
    Perform hierarchical clustering on the given data.
    """
    linkage_matrix = linkage(data, method=method)
    cluster_labels = fcluster(linkage_matrix, t=threshold, criterion='distance')
    return cluster_labels

def sequence_to_binary(sequence, residues_list):
    """Return a 0/1 Series marking which residues in residues_list occur in sequence.

    Residue IDs are matched as whole tokens. A substring test on the raw
    string (`res in sequence`) makes "A_12" match inside "A_123" (issue #10).
    """
    present = set(str(sequence).split())
    binary_vector = [1 if res in present else 0 for res in residues_list]
    return pd.Series(binary_vector, index=residues_list)

def join_boltzmann_weights(data, boltzmann_csv, logger):
    """
    Add a ``boltzmann_weight`` column to a pocket table, from a per-frame CSV.

    The CSV identifies conformations by ``Frame`` (matched against the pocket
    table's own ``Frame`` column) and carries either ``weight`` (larger =
    more stable) or ``free_energy`` in kT (smaller = more stable), which is
    converted as ``weight = exp(-free_energy)``.

    Frames with no entry get NaN and are simply never picked as the Boltzmann
    representative. A CSV that matches *no* frame at all is an error: it
    almost always means the frame identifiers were written by a different
    tool, and silently reporting medoids instead would hide that.
    """
    weights = pd.read_csv(boltzmann_csv)
    if 'Frame' not in weights.columns:
        raise ValueError(f"{boltzmann_csv}: a 'Frame' column is required")
    if 'weight' in weights.columns:
        values = pd.to_numeric(weights['weight'], errors='coerce')
    elif 'free_energy' in weights.columns:
        values = np.exp(-pd.to_numeric(weights['free_energy'], errors='coerce'))
    else:
        raise ValueError(f"{boltzmann_csv}: either a 'weight' or a 'free_energy' column "
                         "is required")
    table = dict(zip(weights['Frame'].astype(str), values))
    joined = data['Frame'].astype(str).map(table)
    matched = int(joined.notna().sum())
    if matched == 0:
        raise ValueError(f"{boltzmann_csv}: none of its {len(table)} frame ids match the "
                         f"{data['Frame'].nunique()} frames in the pocket table")
    logger.info(f'Boltzmann weights: matched {matched} of {len(data)} pockets.')
    return data.assign(boltzmann_weight=joined)


def perform_clustering(infile, outfolder, method, depth, min_prob, config, hierarchical=False,
                       min_cluster_frac=0.10, min_samples=None, optimize_min_samples=False,
                       boltzmann=None, score_column='score'):
    """
    Cluster the pockets in *infile* and write the clusters and their
    representatives to *outfolder*.

    :param min_prob: Discard pockets whose P2Rank probability is below this
        before clustering. ``None`` (the default at the CLI) keeps every
        pocket: a cryptic site can score low and still be real, so the cut is
        something to ask for deliberately rather than to get by default.
    :param min_cluster_frac: Minimum cluster size as a fraction of the number
        of conformations. See :func:`resolve_min_samples`.
    :param min_samples: Absolute minimum cluster size; wins over the fraction.
    :param optimize_min_samples: Sweep the minimum cluster size and keep the
        best-scoring value instead of fixing it (legacy behaviour).
    :param boltzmann: Optional CSV with a per-conformation Boltzmann weight,
        used for the ``boltzmann`` representative. Columns: ``Frame`` and
        ``weight``; a ``free_energy`` column (in kT) is accepted instead and
        converted with ``weight = exp(-free_energy)``.
    :param score_column: Which column ranks "most druggable" in a cluster.
    """
    logger = config['logger']

    if not os.path.exists(outfolder):
        os.makedirs(outfolder)

    data = pd.read_csv(infile)

    # Filter by min_prob
    if min_prob is None:
        logger.info(f'No probability cut applied; clustering all {len(data)} pockets.')
    else:
        before = len(data)
        data = data[pd.to_numeric(data['probability'], errors='coerce') >= min_prob]
        logger.info(f'Probability cut at {min_prob}: kept {len(data)} of {before} pockets.')
    if data.empty:
        raise ValueError(f"no pockets left to cluster in {infile}"
                         + ("" if min_prob is None else f" at min_prob={min_prob}"))

    data = data.reset_index(drop=True)
    weight_column = None
    if boltzmann is not None:
        data = join_boltzmann_weights(data, boltzmann, logger)
        weight_column = 'boltzmann_weight'

    all_residues = []
    for index, row in data.iterrows():
        residues_in_row = row['residues'].split(' ')
        all_residues.extend(residues_in_row)

    # Remove '' from all_residues
    all_residues = [residue for residue in all_residues if residue != '']

    unique_residues = sorted(list(set(all_residues)))  # Get unique residues and sort them for consistency

    # Apply the function and create the binary DataFrame
    logger.info('Binarizing the pocket data frame.')
    binary_df = data['residues'].apply(lambda res_str: sequence_to_binary(res_str, unique_residues))
    #binary_df.to_csv(os.path.join(outfolder,'binary_df.csv')) # For debugging.

    # Concatenate with the original DataFrame (optional)
    data = pd.concat([data, binary_df], axis=1)

    if method == 'dbscan':
        logger.info('Clustering using the DBSCAN algorithm.')

        # Merge Frame and pocket_index columns to be use it as index
        data['Frame_pocket_index'] = data['Frame'].astype(str) + '_' + data['pocket_index'].astype(str)

        # Set Frame column as the index.
        data = data.set_index('Frame_pocket_index')

        data_2cluster = data[['Frame']+list(unique_residues)].copy()
        #data_2cluster.to_csv(os.path.join(outfolder,'data_2cluster.csv')) # For debugging.

        num_frames = int(data['Frame'].nunique())
        best_model, best_silhouette, __ = dbscan_pockets(
            data_2cluster, unique_residues, logger, min_cluster_frac=min_cluster_frac,
            min_samples=min_samples, optimize_min_samples=optimize_min_samples)

        logger.info(f"Best Silhouette Score: {best_silhouette}")

        # Every run leaves a summary, successful or not. A clustering that
        # found nothing used to write no file at all, which from the outside
        # is indistinguishable from a step that never ran.
        summary = dict(status='ok' if best_model else 'no_clustering',
                       n_pockets=int(len(data)), n_frames=num_frames,
                       min_prob=min_prob, min_cluster_frac=min_cluster_frac,
                       min_samples=min_samples, optimize_min_samples=optimize_min_samples,
                       n_residue_columns=len(unique_residues),
                       silhouette=None, eps=None, dbscan_min_samples=None,
                       n_clusters=0, noise_fraction=None)

        # Get the labels from the best model:
        if best_model:
            labels = best_model.labels_
            data['cluster'] = labels # Add cluster labels back to the original dataframe
            data.to_csv(os.path.join(outfolder,'pockets_clustered.csv'))
            cluster_members = {lbl: data[data['cluster'] == lbl] for lbl in np.unique(labels) if lbl != -1}

            if hierarchical:
                logger.info('Performing hierarchical clustering within DBSCAN clusters.')
                for cluster_label, cluster_data in cluster_members.items():
                    logger.info(f'Processing DBSCAN cluster {cluster_label} with {len(cluster_data)} members.')
                    hierarchical_labels = hierarchical_clustering(
                        cluster_data[unique_residues], method='ward', threshold=1.0
                    )

                    cluster_data = cluster_data.copy() #Create a copy to avoid SettingWithCopyWarning (which we don't want to see)
                    cluster_data.loc[:, 'hierarchical_cluster'] = hierarchical_labels
                    cluster_data.to_csv(
                        os.path.join(outfolder, f'cluster_{cluster_label}_hierarchical.csv')
                    )
                logger.info('Hierarchical clustering complete.')

            for lbl in np.unique(labels):
                if lbl == -1:
                    percentage_noise = (labels == -1).sum() / len(labels) * 100
                    logger.info(f"Percentage of noise pockets: {percentage_noise:.2f}%")
                else:
                    percentage_cluster = (labels == lbl).sum() / len(labels) * 100
                    logger.info(f"Percentage of cluster {lbl}: {percentage_cluster:.2f}%")
            logger.info('Identifying cluster representatives...')
            representatives = get_cluster_representatives(
                data, labels, unique_residues, weight_column=weight_column,
                score_column=score_column, logger=logger)
            counts = representatives['representative_type'].value_counts().to_dict()
            logger.info(f'Identifying cluster representatives... Done: {counts}')
            logger.info('Saving cluster representatives to a CSV file...')
            representatives.to_csv(os.path.join(outfolder,'cluster_representatives.csv'))
            summary.update(
                silhouette=float(best_silhouette), eps=float(best_model.eps),
                dbscan_min_samples=int(best_model.min_samples),
                n_clusters=int(len({int(l) for l in labels if l != -1})),
                noise_fraction=float((labels == -1).sum() / len(labels)),
                representatives=counts)
            logger.info('Clustering complete.')

        else:
            # A warning, not an info line: for a protein with a single binding
            # site no eps yields the two clusters the silhouette score needs,
            # and the caller has to be able to tell that apart from a crash.
            logger.warning(
                "No suitable DBSCAN model found: no eps gave two or more clusters at "
                f"min_samples from min_cluster_frac={min_cluster_frac}/"
                f"min_samples={min_samples} over {num_frames} conformations. "
                "No cluster representatives were written. Consider a smaller "
                "--min_cluster_frac, or --optimize_min_samples, or --method hierarchical.")

        with open(os.path.join(outfolder, 'clustering_summary.json'), 'w') as fh:
            json.dump(summary, fh, indent=2, sort_keys=True, default=str)
            fh.write('\n')
        return summary

# ==========================================
# Functions from plot.py
# ==========================================

def generate_clustermap(infolder, config=None):

    OUTPUT_POCKETS_CSV = os.path.join(infolder, "pocket_clusters/pockets_clustered.csv")

    df_pockets_clustered = pd.read_csv(OUTPUT_POCKETS_CSV)

    # Exclude cluster -1 from the analysis (that is the "noise" cluster)
    df_pockets_clustered = df_pockets_clustered[df_pockets_clustered['cluster'] != -1]

    # --- Parse residues for each frame+cluster ---
    def parse_residues(res_str):
        if pd.isnull(res_str):
            return set()
        return set([r for r in str(res_str).split() if r])

    df_pockets_clustered['residue_set'] = df_pockets_clustered['residues'].apply(parse_residues)

    # Get all unique residues in this simulation
    all_residues = sorted(set.union(*df_pockets_clustered['residue_set']) if len(df_pockets_clustered) > 0 else set())

    # Sort by cluster, then by frame
    df_pockets_clustered.sort_values(['cluster', 'Frame'], inplace=True)

    unique_clusters = df_pockets_clustered['cluster'].unique()
    n_clusters = len(unique_clusters)

    # Calculate number of rows (frames) per cluster
    cluster_sizes = []
    cluster_residues = {}  # Store residues for each cluster
    for clust in unique_clusters:
        cluster_data = df_pockets_clustered[df_pockets_clustered['cluster'] == clust]
        cluster_sizes.append(len(cluster_data))
        # Get unique residues for this cluster
        cluster_residues[clust] = sorted(set.union(*cluster_data['residue_set']) if len(cluster_data) > 0 else set())

    cluster_sizes = np.array(cluster_sizes)
    # Use ratios for height allocation, but cap total height at 14
    min_height = 0.5  # Minimum height per cluster
    total_height = 14
    # Calculate raw ratios
    raw_ratios = cluster_sizes / cluster_sizes.sum()
    # Initial heights
    heights = raw_ratios * total_height
    # Enforce minimum height
    heights = np.maximum(heights, min_height)
    # Renormalize if sum exceeds total_height due to min_height enforcement
    if heights.sum() > total_height:
        heights = heights * (total_height / heights.sum())

    fig, axes = plt.subplots(
        nrows=n_clusters, ncols=1,
        figsize=(18, total_height),
        sharex=True, sharey=False,
        gridspec_kw={'hspace': 0, 'wspace': 0, 'height_ratios': heights}
    )
    if n_clusters == 1:
        axes = [axes]
    cmap_list = sns.color_palette("husl", n_clusters)

    # Store cluster boundaries and data for interaction
    cluster_boundaries = {}
    current_y = 0

    for idx, clust in enumerate(unique_clusters):
        ax = axes[idx]
        clust_df = df_pockets_clustered[df_pockets_clustered['cluster'] == clust]
        index = clust_df['Frame']
        onehot = pd.DataFrame(
            [
                [1 if res in row else 0 for res in all_residues]
                for row in clust_df['residue_set']
            ],
            index=index,
            columns=all_residues
        )

        # Store cluster boundary information
        cluster_boundaries[clust] = {
            'ax': ax,
            'y_start': current_y,
            'y_end': current_y + len(clust_df),
            'residues': cluster_residues[clust],
            'onehot': onehot
        }
        current_y += len(clust_df)

        sns.heatmap(
            onehot,
            cmap=sns.light_palette(cmap_list[idx], as_cmap=True),
            cbar=False,
            ax=ax,
            yticklabels=False,
            xticklabels=False,  # We'll handle x-labels interactively
        )
        ax.set_xlabel("")
        ax.set_ylabel("")
        ax.set_title("")  # No axis titles

        # Add cluster label to the left of each subplot
        ax.text(
            -0.02, 0.5, f"Cluster {clust}",
            va='center', ha='right',
            fontsize=14, fontweight='bold',
            transform=ax.transAxes,
            rotation=0
        )

        ax.margins(0)

    # Interactive functionality
    class InteractiveClusterMap:
        def __init__(self, fig, axes, cluster_boundaries, all_residues):
            self.fig = fig
            self.axes = axes
            self.cluster_boundaries = cluster_boundaries
            self.all_residues = all_residues
            self.tooltip = None

            # Connect events
            self.fig.canvas.mpl_connect('motion_notify_event', self.on_hover)
            self.fig.canvas.mpl_connect('axes_leave_event', self.on_leave)

        def on_hover(self, event):
            if event.inaxes is None:
                self.clear_tooltip()
                return

            # Find which cluster we're hovering over
            for cluster_id, info in self.cluster_boundaries.items():
                if event.inaxes == info['ax']:
                    # Get the heatmap data for this cluster
                    onehot = info['onehot']

                    # Convert mouse coordinates to data coordinates
                    # event.xdata and event.ydata are in data coordinates
                    if event.xdata is not None and event.ydata is not None:
                        x_idx = int(event.xdata)
                        y_idx = int(event.ydata)

                        # Check bounds
                        if 0 <= x_idx < len(self.all_residues) and 0 <= y_idx < len(onehot):
                            residue = self.all_residues[x_idx]

                            # Check if this residue is present in this position (value = 1)
                            if onehot.iloc[y_idx, x_idx] == 1:
                                frame_name = onehot.index[y_idx]
                                self.show_tooltip(event, residue, cluster_id, frame_name)
                            else:
                                self.clear_tooltip()
                        else:
                            self.clear_tooltip()
                    break
            else:
                self.clear_tooltip()

        def on_leave(self, event):
            self.clear_tooltip()

        def show_tooltip(self, event, residue, cluster_id, frame_name):
            # Clear existing tooltip
            self.clear_tooltip()

            # Create tooltip text
            tooltip_text = f"Residue: {residue}\nCluster: {cluster_id}\nFrame: {frame_name}"

            # Create tooltip annotation
            self.tooltip = event.inaxes.annotate(
                tooltip_text,
                xy=(event.xdata, event.ydata),
                xytext=(20, 20),  # Offset from mouse position
                textcoords='offset points',
                bbox=dict(boxstyle='round,pad=0.5', fc='yellow', alpha=0.8),
                arrowprops=dict(arrowstyle='->', connectionstyle='arc3,rad=0'),
                fontsize=10,
                zorder=1000
            )

            self.fig.canvas.draw_idle()

        def clear_tooltip(self):
            if self.tooltip:
                self.tooltip.remove()
                self.tooltip = None
                self.fig.canvas.draw_idle()

    # Create interactive handler
    interactive_handler = InteractiveClusterMap(fig, axes, cluster_boundaries, all_residues)

    plt.subplots_adjust(hspace=0, wspace=0)
    plt.suptitle(f"Residue Composition per Cluster (Hover over heatmap points to see residue details)", y=1.01)
    plt.tight_layout(rect=[0, 0, 1, 0.98])
    plt.show()

# ==========================================
# Main Execution / Subcommand Wrappers
# ==========================================

def full_pipeline(args, config):
    try:
        """Run the full pipeline."""
        logger = config['logger']
        logger.info("Starting the full pocket detection pipeline.")
        outfolder = args.outfolder

        # Modify args.outfolder temporarily to enable extract_to_pdb to write to a subfolder inside main outfolder here.
        args.outfolder = os.path.join(outfolder,'pdbs')

        # Extract frames from XTC to PDB files
        extract_to_pdb(args, config)

        # Add args.infolder needed by detect_pockets.
        args.infolder = args.outfolder

        # Modify args.outfolder temporarily again for detect_pockets to write a subfolder.
        args.outfolder = os.path.join(outfolder,'pockets')

        # Detect pockets on PDB files
        detect_pockets(args, config)

        # Modify args.infolder for cluster_pockets again.
        args.infolder = args.outfolder

        # Set args.infile to the pockets.csv file generated by detect_pockets
        args.infile = os.path.join(args.infolder, "pockets.csv")

        # Modify args.outfolder again
        args.outfolder = os.path.join(outfolder,'pocket_clusters')

        # Perform clustering, identify representatives.
        cluster_pockets(args, config)

        logger.info("Full pocket detection pipeline completed successfully.")

    except Exception as e:
        logger.error(f"Error in pocket detection process: {str(e)}")
        raise

def extract_to_pdb(args, config):
    """Extract frames from XTC to PDB files."""
    xtc_file = args.xtc
    topology_file = args.topology
    stride = args.stride
    outfolder = args.outfolder
    overwrite = args.overwrite
    logger = config['logger']
    logger.info(f"Extracting frames from XTC file: {xtc_file}")

    # Convert XTC to PDB
    pdb_files = xtc_to_pdb_conversion(xtc_file, topology_file,
        stride, outfolder, overwrite, config)

    # Write PDB list to a file
    logger.info("Writing PDB list file")
    pdb_list_file = os.path.join(outfolder, 'pdb_list.ds')
    write_pdb_list(outfolder, pdb_list_file, config)

def detect_pockets(args, config):
    """Detect pockets on PDB files in input folder using p2rank."""
    infolder = os.path.abspath(args.infolder)
    outfolder = args.outfolder
    numthreads = args.numthreads
    logger = config['logger']
    pdb_list_file = os.path.join(infolder,'pdb_list.ds')
    novis = args.novis
    # --novis used to imply --compress, and compress_folder *deletes* the
    # folder it archived. Asking not to keep p2rank's visualizations therefore
    # tarred up and removed the per-structure predictions as well.
    compress = args.compress
    overwrite = args.overwrite

    # Run P2Rank on the PDB list
    run_p2rank(pdb_list_file, outfolder, numthreads, novis, compress, overwrite, config,
               p2rank_config=getattr(args, 'p2rank_config', None))

def cluster_pockets(args, config):
    """Identifies representative pockets via clustering."""
    perform_clustering(
        infile=os.path.abspath(args.infile),
        outfolder=args.outfolder,
        method=args.method,
        depth=args.depth,
        min_prob=args.min_prob,
        config=config,
        hierarchical=args.hierarchical,
        min_cluster_frac=args.min_cluster_frac,
        min_samples=args.min_samples,
        optimize_min_samples=args.optimize_min_samples,
        boltzmann=args.boltzmann,
        score_column=args.score_column,
    )

def plot_clustermap(args):
    """Generate cluster map visualization from clustering results."""
    infolder = os.path.abspath(args.infolder)

    generate_clustermap(
        infolder=infolder
    )

def build_parser():
    """
    Build the command line parser.

    Separate from :func:`main` so the options and their defaults can be
    tested without running anything.
    """
    # Initialize argument parser
    parser = argparse.ArgumentParser(
        description="CLI tool to identify representative small-molecular binding pockets "
         " in protein molecular simulation trajectories using p2rank and via a simple clustering analysis"
    )
    parser.add_argument('--output', type=str, default='.', help='Base output directory (default: current directory)')

    subparsers = parser.add_subparsers(dest="command", help="Available commands")

    def add_clustering_arguments(target):
        """Options shared by `cluster_pockets` and the clustering step of `full_pipeline`."""
        # No default cut: a cryptic pocket can score below any fixed threshold
        # and still be the one worth finding, and a filter applied before
        # clustering cannot be undone afterwards. Ask for it explicitly.
        target.add_argument("--min_prob", type=float, default=None,
                            help="Discard pockets whose p2rank ligand-binding probability is "
                                 "below this before clustering (default: no cut).")
        target.add_argument("--min_cluster_frac", type=float, default=0.10,
                            help="Minimum cluster size as a fraction of the number of "
                                 "conformations: a binding site must recur in at least this "
                                 "share of them (default: 0.10).")
        target.add_argument("--min_samples", type=int, default=None,
                            help="Minimum cluster size as an absolute number of pockets. "
                                 "Overrides --min_cluster_frac.")
        target.add_argument("--optimize_min_samples", action='store_true',
                            help="Sweep the minimum cluster size (0.5-20%% of conformations) "
                                 "and keep the best silhouette score, instead of fixing it. "
                                 "The effective threshold then varies per protein.")
        target.add_argument("--boltzmann", type=str, default=None,
                            help="CSV with a per-conformation Boltzmann weight, used to pick "
                                 "the most stable conformation of each cluster. Columns: "
                                 "'Frame' plus either 'weight' or 'free_energy' (kT).")
        target.add_argument("--score_column", type=str, default="score",
                            choices=["score", "probability"],
                            help="Which p2rank column ranks druggability within a cluster "
                                 "(default: score).")

    # Full pipeline
    parser_full = subparsers.add_parser("full_pipeline", help="Full pipeline for pocket prediction.")
    parser_full.add_argument("--xtc", required=True, help="Input XTC trajectory file.")
    parser_full.add_argument("--topology", required=True, help="Topology PDB/GRO file.")
    parser_full.add_argument("--depth", type=int, default=4, help="Clustering depth.")
    parser_full.add_argument("--method", type=str,  default="dbscan", choices=["hierarchical","dbscan"],
                                help='Clustering method. Choose between hierarchical and dbscan.')
    add_clustering_arguments(parser_full)
    parser_full.add_argument("--p2rank_config", type=str, default=None,
                             help="p2rank configuration to run with (-c), e.g. 'alphafold' "
                                  "for AlphaFold models whose B-factors hold pLDDT.")
    parser_full.add_argument('--novis', action='store_true', help='Do not keep visualizations generated by p2rank.')
    parser_full.add_argument('--compress', action='store_true', help='Compress p2rank output directory.')
    parser_full.add_argument("--numthreads", type=int, default=4, help="Number of parallel threads (default: 4)."),
    parser_full.add_argument("--stride", type=int, default=1, help="Stride applied for frame extraction."),
    parser_full.add_argument("--overwrite", action='store_true', help="Overwrite existing output directory.")
    parser_full.add_argument('--outfolder', type=str, default='.', help='Output folder.')
    parser_full.add_argument('--hierarchical', action='store_true', help='Perform hierarchical clustering within DBSCAN clusters.')


    # Extract frames from XTC
    parser_convert = subparsers.add_parser("extract_to_pdb", help="Extract frames from XTC to PDB files.")
    parser_convert.add_argument("--xtc", required=True, help="Input XTC trajectory file.")
    parser_convert.add_argument("--topology", required=True, help="Topology PDB/GRO file.")
    parser_convert.add_argument("--stride", type=int, default=1, help="Stride applied for frame extraction.")
    parser_convert.add_argument('--outfolder', type=str, help='Output folder.')
    parser_convert.add_argument('--overwrite', action='store_true', help='Overwrite existing output directory.')

    # Predict pockets
    parser_detect = subparsers.add_parser("detect_pockets", help="Detect pockets on PDB files in input folder using p2rank.")
    parser_detect.add_argument("--numthreads", type=int, default=4, help="Number of parallel threads (default: 4).")
    parser_detect.add_argument('--infolder', type=str, help='Input folder containing PDB files (should be generated by extract_to_pdb).')
    parser_detect.add_argument('--outfolder', type=str, help='Output folder.')
    parser_detect.add_argument('--novis', action='store_true', help='Do not keep visualizations generated by p2rank.')
    parser_detect.add_argument('--compress', action='store_true',
                               help='Compress the p2rank output directory into a .tar.gz '
                                    '(the uncompressed folder is then deleted).')
    parser_detect.add_argument("--p2rank_config", type=str, default=None,
                               help="p2rank configuration to run with (-c), e.g. 'alphafold' "
                                    "for AlphaFold models whose B-factors hold pLDDT.")
    parser_detect.add_argument('--overwrite', action='store_true', help='Overwrite existing output directory.')

    # Cluster pockets
    parser_cluster = subparsers.add_parser("cluster_pockets",help="Clusters identified pockets based on binary feature vectors "
                                           "denoting residue presence in the pocket.")
    parser_cluster.add_argument("--infile", type=str, help='Input CSV file produced by predict_pockets (pockets.csv).')
    parser_cluster.add_argument("--outfolder", type=str, help='Output folder.')
    parser_cluster.add_argument("--method", type=str, default="dbscan", choices=["hierarchical","dbscan"],
                                help='Clustering method. Choose between hierarchical and dbscan.')
    parser_cluster.add_argument("--depth", type=int, default=4,
                                help='Clustering depth parameter for identification of representatives pockets from '
                                'hierarchical clustering.')
    add_clustering_arguments(parser_cluster)
    parser_cluster.add_argument('--hierarchical', action='store_true', help='Perform hierarchical clustering within DBSCAN clusters.')
    parser_cluster.add_argument('--overwrite', action='store_true', help='Overwrite existing output directory.')

    # Plot cluster map
    parser_plot = subparsers.add_parser("plot_clustermap", help="Generate cluster map visualization from clustering results.")
    parser_plot.add_argument("--infolder", type=str, help='Input folder containing clustering results (output from cluster_pockets).')

    return parser


def main():
    parser = build_parser()
    args = parser.parse_args()

    if args.command is None:
        parser.print_help()
        return  # Exit without running anything

    # Load configuration with user-specified output directory
    if not args.command == "plot_clustermap":
        config = get_config(args.outfolder, args.overwrite)

    # Execute commands
    if args.command == "full_pipeline":
        full_pipeline(args, config)
    elif args.command == "extract_to_pdb":
        extract_to_pdb(args, config)
    elif args.command == "detect_pockets":
        detect_pockets(args, config)
    elif args.command == "cluster_pockets":
        cluster_pockets(args, config)
    elif args.command == "plot_clustermap":
        plot_clustermap(args)
    else:
        parser.print_help()

if __name__ == "__main__":
    main()
