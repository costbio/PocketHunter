"""
Tests for PocketHunter.

Each test pins one behaviour that was wrong, or one parameter whose default
matters scientifically, so that a regression shows up as a failure rather than
as a plausible-looking output file. Nothing here needs p2rank, java or a GPU.

Run from the repository root::

    python -m pytest tests/ -v
"""

import csv
import json
import logging
import math
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import pockethunter as ph


@pytest.fixture
def config():
    """A `config` dict like get_config() builds, without the log file."""
    logger = logging.getLogger("pockethunter.test")
    logger.addHandler(logging.NullHandler())
    return {"logger": logger}


# ---------------------------------------------------------------------------
# sequence_to_binary: residue ids are whole tokens (issue #10)
# ---------------------------------------------------------------------------

def test_sequence_to_binary_matches_whole_tokens():
    """"A_12" must not match inside "A_123" (issue #10)."""
    residues = ["A_1", "A_12", "A_123"]
    vector = ph.sequence_to_binary("A_123", residues)
    assert list(vector) == [0, 0, 1]


def test_sequence_to_binary_marks_every_member():
    residues = ["A_1", "A_2", "B_10"]
    vector = ph.sequence_to_binary("A_1 B_10", residues)
    assert list(vector) == [1, 0, 1]
    assert list(vector.index) == residues


def test_sequence_to_binary_handles_empty_and_padded():
    residues = ["A_1", "A_2"]
    assert list(ph.sequence_to_binary("", residues)) == [0, 0]
    assert list(ph.sequence_to_binary("  A_2   ", residues)) == [0, 1]


# ---------------------------------------------------------------------------
# merge_to_csv: the p2rank score and the pocket centre survive
# ---------------------------------------------------------------------------

P2RANK_HEADER = ("name,  rank,   score,  probability, sas_points, surf_atoms,"
                 "  center_x,  center_y,  center_z, residue_ids, surf_atom_ids")


def _write_p2rank_predictions(folder, frame, rows):
    """Write one p2rank-style predictions CSV for *frame* into *folder*."""
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, f"traj_{frame}.pdb_predictions.csv")
    with open(path, "w") as fh:
        fh.write(P2RANK_HEADER + "\n")
        for r in rows:
            fh.write("{name},{rank},{score},{prob},{sas},{surf},"
                     "{x},{y},{z},{res},{atoms}\n".format(**r))
    return path


def test_merge_to_csv_keeps_score_and_centre(tmp_path, config):
    """These four columns are what a docking box and a score-based pick need."""
    _write_p2rank_predictions(
        str(tmp_path / "p2rank_output"), 0,
        [dict(name="pocket1", rank=1, score=22.5, prob=0.78, sas=120, surf=55,
              x=1.5, y=-2.25, z=3.0, res="A_12 A_123", atoms="1 2")])

    out = ph.merge_to_csv(str(tmp_path), config)

    rows = list(csv.DictReader(open(out)))
    assert len(rows) == 1
    row = rows[0]
    assert row["score"] == "22.5"
    assert (row["center_x"], row["center_y"], row["center_z"]) == ("1.5", "-2.25", "3.0")
    assert row["pocket_name"] == "pocket1"
    # the historical columns keep their meaning
    assert row["Frame"] == "0"
    assert row["pocket_index"] == "1"
    assert row["probability"] == "0.78"
    assert row["residues"] == "A_12 A_123"


def test_merge_to_csv_header_is_the_documented_one(tmp_path, config):
    _write_p2rank_predictions(
        str(tmp_path / "p2rank_output"), 3,
        [dict(name="pocket1", rank=1, score=1, prob=0.1, sas=1, surf=1,
              x=0, y=0, z=0, res="A_1", atoms="1")])
    out = ph.merge_to_csv(str(tmp_path), config)
    with open(out) as fh:
        header = next(csv.reader(fh))
    assert header == ph.POCKET_CSV_COLUMNS


def test_merge_to_csv_tolerates_unpadded_p2rank_header(tmp_path, config):
    """p2rank's column padding has changed between releases."""
    folder = tmp_path / "p2rank_output"
    folder.mkdir()
    (folder / "traj_7.pdb_predictions.csv").write_text(
        "name,rank,score,probability,sas_points,surf_atoms,"
        "center_x,center_y,center_z,residue_ids,surf_atom_ids\n"
        "pocket1,1,9.5,0.44,10,5,1.0,2.0,3.0,A_5,1\n")
    rows = list(csv.DictReader(open(ph.merge_to_csv(str(tmp_path), config))))
    assert rows[0]["score"] == "9.5" and rows[0]["center_z"] == "3.0"


# ---------------------------------------------------------------------------
# resolve_min_samples: the minimum cluster size is a parameter
# ---------------------------------------------------------------------------

def test_min_samples_is_ten_percent_of_conformations_by_default():
    assert ph.resolve_min_samples(1000, 0.10) == 100
    assert ph.resolve_min_samples(165, 0.10) == 17      # ceil(16.5)


def test_min_samples_absolute_overrides_the_fraction():
    assert ph.resolve_min_samples(1000, 0.10, min_samples=3) == 3


def test_min_samples_never_drops_below_two():
    # DBSCAN with min_samples=1 cannot call anything noise.
    assert ph.resolve_min_samples(5, 0.10) == 2
    assert ph.resolve_min_samples(1000, 0.10, min_samples=1) == 2


@pytest.mark.parametrize("frac", [0, -0.1, 1.5])
def test_min_samples_rejects_an_impossible_fraction(frac):
    with pytest.raises(ValueError):
        ph.resolve_min_samples(100, frac)


def test_min_samples_requires_one_of_the_two():
    with pytest.raises(ValueError):
        ph.resolve_min_samples(100, None, None)


# ---------------------------------------------------------------------------
# get_cluster_representatives: the three picks the proposal asks for
# ---------------------------------------------------------------------------

def _planted_cluster():
    """
    One cluster of four pockets where each criterion has a different winner.

    Centres sit on a line, so the one nearest the centroid is unambiguous;
    the best score and the best Boltzmann weight are deliberately elsewhere.
    """
    residues = ["A_1", "A_2", "A_3"]
    frame = pd.DataFrame(
        [  # name          x    y    z   score  weight   membership
            ("edge_low",   0.0, 0.0, 0.0,  1.0, 0.10, (1, 1, 0)),
            ("centre",     4.5, 0.0, 0.0,  2.0, 0.20, (1, 1, 1)),
            ("best_score", 9.0, 0.0, 0.0, 99.0, 0.30, (1, 0, 1)),
            ("most_stable", 4.6, 0.0, 0.0, 3.0, 0.90, (1, 1, 1)),
        ],
        columns=["pocket_name", "center_x", "center_y", "center_z",
                 "score", "boltzmann_weight", "membership"])
    for i, res in enumerate(residues):
        frame[res] = [m[i] for m in frame["membership"]]
    frame = frame.drop(columns=["membership"]).set_index("pocket_name")
    # centroid x = (0 + 4.5 + 9 + 4.6) / 4 = 4.525, so "centre" (4.5) wins
    # over "most_stable" (4.6)
    return frame, residues


def test_representatives_are_the_three_planted_winners():
    data, residues = _planted_cluster()
    labels = np.zeros(len(data), dtype=int)

    reps = ph.get_cluster_representatives(
        data, labels, residues, weight_column="boltzmann_weight")

    picked = dict(zip(reps["representative_type"], reps.index))
    assert picked["geometric_center"] == "centre"
    assert picked["p2rank_score"] == "best_score"
    assert picked["boltzmann"] == "most_stable"
    assert "medoid" in picked
    assert list(reps["cluster"].unique()) == [0]


def test_representatives_rank_by_probability_when_asked():
    data, residues = _planted_cluster()
    data["probability"] = [0.9, 0.1, 0.2, 0.3]        # best is "edge_low"
    reps = ph.get_cluster_representatives(data, np.zeros(len(data), dtype=int),
                                          residues, score_column="probability")
    picked = dict(zip(reps["representative_type"], reps.index))
    assert picked["p2rank_score"] == "edge_low"


def test_every_cluster_gets_its_own_representatives():
    data, residues = _planted_cluster()
    two = pd.concat([data, data.rename(index=lambda i: i + "_b")])
    labels = np.array([0] * len(data) + [1] * len(data))

    reps = ph.get_cluster_representatives(two, labels, residues,
                                          weight_column="boltzmann_weight")

    assert sorted(reps["cluster"].unique()) == [0, 1]
    for cluster in (0, 1):
        kinds = set(reps[reps["cluster"] == cluster]["representative_type"])
        assert {"geometric_center", "p2rank_score", "boltzmann"} <= kinds


def test_noise_pockets_get_no_representative():
    data, residues = _planted_cluster()
    labels = np.array([-1, -1, -1, -1])
    reps = ph.get_cluster_representatives(data, labels, residues,
                                          weight_column="boltzmann_weight")
    assert reps.empty


def test_a_representative_is_skipped_not_substituted(caplog):
    """
    Without pocket centres there is no geometric_center representative, and
    nothing else is relabelled as one. A silent substitution would make a
    score-based pick look like a geometry-based one.
    """
    data, residues = _planted_cluster()
    data = data.drop(columns=["center_x", "center_y", "center_z"])
    logger = logging.getLogger("pockethunter.test.skip")

    with caplog.at_level(logging.WARNING, logger=logger.name):
        reps = ph.get_cluster_representatives(
            data, np.zeros(len(data), dtype=int), residues,
            weight_column="boltzmann_weight", logger=logger)

    kinds = set(reps["representative_type"])
    assert "geometric_center" not in kinds
    assert {"p2rank_score", "boltzmann", "medoid"} <= kinds
    assert "geometric_center" in caplog.text


def test_missing_boltzmann_weights_only_drop_that_pick(caplog):
    data, residues = _planted_cluster()
    logger = logging.getLogger("pockethunter.test.noweight")
    with caplog.at_level(logging.WARNING, logger=logger.name):
        reps = ph.get_cluster_representatives(data, np.zeros(len(data), dtype=int),
                                              residues, logger=logger)
    kinds = set(reps["representative_type"])
    assert "boltzmann" not in kinds
    assert {"geometric_center", "p2rank_score"} <= kinds


# ---------------------------------------------------------------------------
# join_boltzmann_weights
# ---------------------------------------------------------------------------

def test_boltzmann_weights_join_on_frame(tmp_path, config):
    pockets = pd.DataFrame({"Frame": [0, 0, 10], "probability": [0.5, 0.4, 0.3]})
    csv_path = tmp_path / "w.csv"
    csv_path.write_text("Frame,weight\n0,0.9\n10,0.1\n")

    joined = ph.join_boltzmann_weights(pockets, str(csv_path), config["logger"])

    assert list(joined["boltzmann_weight"]) == [0.9, 0.9, 0.1]


def test_free_energy_becomes_a_weight(tmp_path, config):
    """Lower free energy must mean a larger weight."""
    pockets = pd.DataFrame({"Frame": [1, 2]})
    csv_path = tmp_path / "f.csv"
    csv_path.write_text("Frame,free_energy\n1,0.0\n2,5.0\n")

    joined = ph.join_boltzmann_weights(pockets, str(csv_path), config["logger"])

    assert joined["boltzmann_weight"].iloc[0] == pytest.approx(1.0)
    assert joined["boltzmann_weight"].iloc[1] == pytest.approx(math.exp(-5.0))
    assert joined["boltzmann_weight"].iloc[0] > joined["boltzmann_weight"].iloc[1]


def test_unmatched_frames_are_an_error_not_a_quiet_nan(tmp_path, config):
    pockets = pd.DataFrame({"Frame": [0, 1]})
    csv_path = tmp_path / "w.csv"
    csv_path.write_text("Frame,weight\nframe_0,0.9\n")
    with pytest.raises(ValueError, match="match"):
        ph.join_boltzmann_weights(pockets, str(csv_path), config["logger"])


def test_boltzmann_csv_needs_a_usable_column(tmp_path, config):
    pockets = pd.DataFrame({"Frame": [0]})
    bad = tmp_path / "b.csv"
    bad.write_text("Frame,something\n0,1\n")
    with pytest.raises(ValueError, match="weight"):
        ph.join_boltzmann_weights(pockets, str(bad), config["logger"])


# ---------------------------------------------------------------------------
# perform_clustering, end to end on a synthetic pocket table
# ---------------------------------------------------------------------------

def _two_site_pockets_csv(path, n_frames=30):
    """
    A pocket table with three recurring sites, plus one rare fourth site.

    Sites A (probability 0.80) and C (0.60) are above the 0.5 that used to be
    the default cut; site B (0.20) is below it. The rare site appears in two
    frames only, so a 10 % floor at 30 conformations (min_samples = 3) must
    leave it as noise.
    """
    rows = []
    for frame in range(n_frames):
        rows.append(dict(
            frame=frame, index=1, prob=0.80, score=20 + frame * 0.1,
            x=0.0 + frame * 0.01, y=0.0, z=0.0,
            residues=" ".join(f"A_{i}" for i in range(1, 9))))
        rows.append(dict(
            frame=frame, index=2, prob=0.20, score=5 + frame * 0.1,
            x=30.0, y=0.0, z=0.0,
            residues=" ".join(f"A_{i}" for i in range(50, 58))))
        rows.append(dict(
            frame=frame, index=4, prob=0.60, score=12 + frame * 0.1,
            x=-30.0, y=0.0, z=0.0,
            residues=" ".join(f"A_{i}" for i in range(70, 78))))
        if frame < 2:
            rows.append(dict(
                frame=frame, index=3, prob=0.30, score=9.0,
                x=60.0, y=0.0, z=0.0,
                residues=" ".join(f"A_{i}" for i in range(90, 98))))
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(ph.POCKET_CSV_COLUMNS)
        for r in rows:
            w.writerow([f"traj_{r['frame']}.pdb", r["frame"], r["index"], r["prob"],
                        r["residues"], f"pocket{r['index']}", r["score"],
                        r["x"], r["y"], r["z"]])
    return len(rows)


def test_clustering_without_a_probability_cut_keeps_every_pocket(tmp_path, config):
    """
    The low-probability site must reach the clustering.

    Site B scores 0.20, below the 0.5 that used to be the default: it was
    discarded before DBSCAN ever saw it. This is the behaviour the None
    default exists for.
    """
    infile = tmp_path / "pockets.csv"
    _two_site_pockets_csv(str(infile))
    out = tmp_path / "clusters"

    ph.perform_clustering(str(infile), str(out), "dbscan", 4, None, config)

    clustered = pd.read_csv(out / "pockets_clustered.csv")
    assert len(clustered) == len(pd.read_csv(infile))
    kept = {r.split()[0] for r in clustered["residues"]}
    assert "A_50" in kept, "the 0.20-probability site was dropped"
    assert clustered["cluster"].nunique() >= 2


def test_clustering_with_a_probability_cut_drops_the_weak_site(tmp_path, config):
    infile = tmp_path / "pockets.csv"
    _two_site_pockets_csv(str(infile))
    out = tmp_path / "clusters"

    summary = ph.perform_clustering(str(infile), str(out), "dbscan", 4, 0.5, config)

    clustered = pd.read_csv(out / "pockets_clustered.csv")
    kept = {r.split()[0] for r in clustered["residues"]}
    assert "A_50" not in kept, "the 0.20-probability site survived a 0.5 cut"
    assert {"A_1", "A_70"} <= kept
    assert summary["min_prob"] == 0.5


def test_a_run_that_finds_no_clustering_still_says_so(tmp_path, config, caplog):
    """
    One site alone gives one cluster, which the silhouette sweep cannot score.

    That is a legitimate outcome, but it used to write no file at all -- the
    same as a crash. Now it leaves a summary saying what happened.
    """
    infile = tmp_path / "pockets.csv"
    with open(infile, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(ph.POCKET_CSV_COLUMNS)
        for frame in range(20):
            w.writerow([f"traj_{frame}.pdb", frame, 1, 0.8,
                        " ".join(f"A_{i}" for i in range(1, 9)),
                        "pocket1", 20.0, 0.0, 0.0, 0.0])
    out = tmp_path / "clusters"

    with caplog.at_level(logging.WARNING):
        summary = ph.perform_clustering(str(infile), str(out), "dbscan", 4, None, config)

    assert summary["status"] == "no_clustering"
    assert summary["n_clusters"] == 0
    assert json.loads((out / "clustering_summary.json").read_text())["status"] == "no_clustering"
    assert not (out / "cluster_representatives.csv").exists()
    assert "No suitable DBSCAN model" in caplog.text


def test_the_summary_records_the_parameters_actually_used(tmp_path, config):
    infile = tmp_path / "pockets.csv"
    _two_site_pockets_csv(str(infile), n_frames=30)
    out = tmp_path / "clusters"

    summary = ph.perform_clustering(str(infile), str(out), "dbscan", 4, None, config,
                                    min_cluster_frac=0.10)

    on_disk = json.loads((out / "clustering_summary.json").read_text())
    assert on_disk == {k: v for k, v in summary.items()}
    assert on_disk["status"] == "ok"
    assert on_disk["n_frames"] == 30
    assert on_disk["dbscan_min_samples"] == 3        # ceil(0.10 * 30)
    assert on_disk["n_clusters"] >= 2
    assert 0.0 <= on_disk["noise_fraction"] < 1.0


def test_clustering_writes_the_three_representatives(tmp_path, config):
    infile = tmp_path / "pockets.csv"
    _two_site_pockets_csv(str(infile))
    weights = tmp_path / "w.csv"
    weights.write_text("Frame,free_energy\n"
                       + "".join(f"{f},{(f - 7) ** 2 / 10}\n" for f in range(30)))
    out = tmp_path / "clusters"

    ph.perform_clustering(str(infile), str(out), "dbscan", 4, None, config,
                          boltzmann=str(weights))

    reps = pd.read_csv(out / "cluster_representatives.csv")
    for cluster, group in reps.groupby("cluster"):
        kinds = set(group["representative_type"])
        assert {"geometric_center", "p2rank_score", "boltzmann"} <= kinds, cluster
    # frame 7 has the lowest free energy, so it is the most stable conformation
    assert (reps[reps["representative_type"] == "boltzmann"]["Frame"] == 7).all()


def test_the_rare_site_stays_noise_under_the_ten_percent_floor(tmp_path, config):
    infile = tmp_path / "pockets.csv"
    _two_site_pockets_csv(str(infile), n_frames=30)
    out = tmp_path / "clusters"

    ph.perform_clustering(str(infile), str(out), "dbscan", 4, None, config,
                          min_cluster_frac=0.10)

    clustered = pd.read_csv(out / "pockets_clustered.csv")
    rare = clustered[clustered["residues"].str.startswith("A_90")]
    assert len(rare) == 2
    assert (rare["cluster"] == -1).all(), "a 2-of-30 site passed a 10% floor"


def test_an_empty_input_is_an_error(tmp_path, config):
    infile = tmp_path / "pockets.csv"
    _two_site_pockets_csv(str(infile))
    with pytest.raises(ValueError, match="no pockets left"):
        ph.perform_clustering(str(infile), str(tmp_path / "o"), "dbscan", 4, 0.99, config)


# ---------------------------------------------------------------------------
# CLI defaults and wiring
# ---------------------------------------------------------------------------

def _parse(argv):
    """Parse *argv* with PocketHunter's own parser."""
    return ph.build_parser().parse_args(argv)


def test_cli_min_prob_defaults_to_no_cut():
    args = _parse(["cluster_pockets", "--infile", "p.csv", "--outfolder", "o"])
    assert args.min_prob is None


def test_cli_min_cluster_frac_defaults_to_the_proposals_ten_percent():
    args = _parse(["cluster_pockets", "--infile", "p.csv", "--outfolder", "o"])
    assert args.min_cluster_frac == 0.10
    assert args.min_samples is None
    assert args.optimize_min_samples is False


def test_cli_full_pipeline_shares_the_clustering_options():
    args = _parse(["full_pipeline", "--xtc", "t.xtc", "--topology", "t.gro",
                   "--outfolder", "o"])
    assert args.min_prob is None
    assert args.min_cluster_frac == 0.10
    assert args.score_column == "score"


def test_novis_no_longer_implies_compress(tmp_path, config, monkeypatch):
    """`--novis` used to tar the p2rank output and delete the folder."""
    seen = {}
    # detect_pockets now refuses a folder with no structure in it, so give
    # it one: this test is about which flags get forwarded, nothing else.
    (tmp_path / "frame_0.pdb").write_text("ATOM\nEND\n")

    def fake_run_p2rank(pdb_list_file, output_dir, numthreads, novis, compress,
                        overwrite, config, p2rank_config=None):
        seen.update(novis=novis, compress=compress, p2rank_config=p2rank_config)

    monkeypatch.setattr(ph, "run_p2rank", fake_run_p2rank)

    class Args:
        infolder = str(tmp_path)
        outfolder = str(tmp_path / "out")
        numthreads = 1
        novis = True
        compress = False
        overwrite = False
        p2rank_config = "alphafold"

    ph.detect_pockets(Args(), config)

    assert seen == dict(novis=True, compress=False, p2rank_config="alphafold")


# ---------------------------------------------------------------------------
# p2rank invocation
# ---------------------------------------------------------------------------

def test_p2rank_executable_honours_the_environment(monkeypatch):
    monkeypatch.setenv("P2RANK", "/opt/p2rank/prank")
    assert ph.p2rank_executable() == "/opt/p2rank/prank"


def test_p2rank_executable_falls_back_to_the_bundled_copy(monkeypatch):
    monkeypatch.delenv("P2RANK", raising=False)
    assert ph.p2rank_executable().endswith(os.path.join("tools", "p2rank", "prank"))


def test_p2rank_failure_raises_and_keeps_the_log(tmp_path, config, monkeypatch):
    """A p2rank crash used to leave an empty pockets.csv and exit 0."""
    monkeypatch.setenv("P2RANK", "/bin/false")
    (tmp_path / "pdb_list.ds").write_text("x.pdb\n")

    with pytest.raises(RuntimeError, match="status 1"):
        ph.run_p2rank(str(tmp_path / "pdb_list.ds"), str(tmp_path), 1,
                      True, False, True, config)

    assert (tmp_path / "p2rank.log").exists()


def test_p2rank_is_called_without_a_shell(tmp_path, config, monkeypatch):
    """A path with a space must not be split, and -c must be passed through."""
    recorded = {}

    class Result:
        returncode = 0

    def fake_run(command, **kwargs):
        recorded["command"] = command
        recorded["shell"] = kwargs.get("shell", False)
        os.makedirs(os.path.join(str(tmp_path), "p2rank_output"), exist_ok=True)
        return Result()

    monkeypatch.setattr(ph.subprocess, "run", fake_run)
    monkeypatch.setenv("P2RANK", "/opt/my tools/prank")

    ph.run_p2rank("list with space.ds", str(tmp_path), 4, True, False, True, config,
                  p2rank_config="alphafold")

    assert isinstance(recorded["command"], list)
    assert recorded["shell"] is False
    assert "/opt/my tools/prank" in recorded["command"]
    assert "list with space.ds" in recorded["command"]
    assert recorded["command"][recorded["command"].index("-c") + 1] == "alphafold"


# ==========================================
# Ensemble docking
# ==========================================

def test_parse_smina_affinity_takes_the_best_mode():
    """The score of a run is its best pose, whatever order SMINA printed."""
    stdout = (
        "mode |   affinity | dist from best mode\n"
        "-----+------------+----------------------\n"
        "1       -8.4       0.000      0.000\n"
        "2       -7.9       1.234      2.345\n"
        "3       -6.1       2.000      3.000\n")
    assert ph.parse_smina_affinity(stdout) == -8.4


def test_parse_smina_affinity_returns_none_without_a_pose():
    """An empty table is 'no pose', not a score of zero."""
    stdout = ("mode |   affinity | dist from best mode\n"
              "-----+------------+----------------------\n")
    assert ph.parse_smina_affinity(stdout) is None


def test_receptor_for_site_strips_the_predictions_suffix(tmp_path):
    """pockets.csv names the P2Rank CSV; the receptor is that name without it."""
    pdb = tmp_path / "samples_md_equil_30.pdb"
    pdb.write_text("ATOM\n")
    row = {"File name": "samples_md_equil_30.pdb_predictions", "Frame": 30}
    assert ph.receptor_for_site(row, str(tmp_path)) == str(pdb)


def test_receptor_for_site_falls_back_to_the_frame_number(tmp_path):
    """A missing/renamed File name must not lose the pocket: Frame still finds it."""
    pdb = tmp_path / "traj_7.pdb"
    pdb.write_text("ATOM\n")
    row = {"File name": "", "Frame": 7}
    assert ph.receptor_for_site(row, str(tmp_path)) == str(pdb)


def test_receptor_for_site_returns_none_when_absent(tmp_path):
    row = {"File name": "nowhere_1.pdb_predictions", "Frame": 1}
    assert ph.receptor_for_site(row, str(tmp_path)) is None


def test_collect_ligands_is_sorted_and_filtered(tmp_path):
    """Run order must not depend on the filesystem, and junk must be skipped."""
    for name in ("b.sdf", "a.smi", "notes.txt", "c.pdbqt"):
        (tmp_path / name).write_text("x")
    names = [os.path.basename(p) for p in ph.collect_ligands(str(tmp_path))]
    assert names == ["a.smi", "b.sdf", "c.pdbqt"]


def test_summarise_keeps_the_best_conformation_per_cluster(config):
    """Ensemble docking reports the best score in a site and which frame gave it."""
    scores = pd.DataFrame([
        {"ligand": "CBT", "cluster": 0, "representative_type": "medoid",
         "Frame": 10, "receptor": "f_10.pdb", "affinity": -6.2, "status": "ok"},
        {"ligand": "CBT", "cluster": 0, "representative_type": "p2rank_score",
         "Frame": 44, "receptor": "f_44.pdb", "affinity": -9.1, "status": "ok"},
        {"ligand": "CBT", "cluster": 1, "representative_type": "medoid",
         "Frame": 3, "receptor": "f_3.pdb", "affinity": -5.0, "status": "ok"},
    ])
    summary = ph.summarise_ensemble_docking(scores, config['logger'])
    best = summary[summary['cluster'] == 0].iloc[0]
    assert best['best_affinity'] == -9.1
    assert best['best_frame'] == 44
    assert best['n_conformations'] == 2
    assert len(summary) == 2


def test_summarise_ignores_failed_runs(config):
    """A timed-out run must not be read as a score."""
    scores = pd.DataFrame([
        {"ligand": "L", "cluster": 0, "representative_type": "medoid", "Frame": 1,
         "receptor": "a.pdb", "affinity": "", "status": "timeout"},
        {"ligand": "L", "cluster": 0, "representative_type": "medoid", "Frame": 2,
         "receptor": "b.pdb", "affinity": -7.0, "status": "ok"},
    ])
    summary = ph.summarise_ensemble_docking(scores, config['logger'])
    assert len(summary) == 1
    assert summary.iloc[0]['best_affinity'] == -7.0
    assert summary.iloc[0]['n_conformations'] == 1


def test_summarise_without_any_success_is_empty_not_wrong(config):
    scores = pd.DataFrame([
        {"ligand": "L", "cluster": 0, "representative_type": "medoid", "Frame": 1,
         "receptor": "a.pdb", "affinity": "", "status": "no pose"}])
    summary = ph.summarise_ensemble_docking(scores, config['logger'])
    assert summary.empty


def test_dock_ensemble_parser_defaults():
    """The docking defaults are part of the method; pin them."""
    args = ph.build_parser().parse_args(
        ["dock_ensemble", "--sites", "s.csv", "--pdbfolder", "p",
         "--ligands", "l", "--outfolder", "o"])
    assert args.box_size == 22.0
    assert args.exhaustiveness == 8
    assert args.seed == 42
    assert args.scoring == "vina"
    assert args.representative_type is None


def test_perform_ensemble_docking_rejects_sites_without_centres(tmp_path, config):
    """A sites file from an older run has no centres; say so instead of guessing one."""
    sites = tmp_path / "pockets.csv"
    pd.DataFrame([{"File name": "a.pdb_predictions", "Frame": 1}]).to_csv(sites, index=False)
    with pytest.raises(ValueError, match="center_x"):
        ph.perform_ensemble_docking(str(sites), str(tmp_path), str(tmp_path),
                                    str(tmp_path / "out"), config)


def test_detect_pockets_writes_a_missing_pdb_list(tmp_path, config, monkeypatch):
    """A folder of structures that never came from a trajectory still works."""
    infolder = tmp_path / "structures"
    infolder.mkdir()
    (infolder / "xtal_0.pdb").write_text("ATOM\nEND\n")
    recorded = {}

    def fake_run_p2rank(pdb_list_file, *args, **kwargs):
        recorded['list'] = pdb_list_file

    monkeypatch.setattr(ph, 'run_p2rank', fake_run_p2rank)
    args = ph.build_parser().parse_args(
        ["detect_pockets", "--infolder", str(infolder),
         "--outfolder", str(tmp_path / "out")])
    ph.detect_pockets(args, config)
    assert os.path.exists(recorded['list'])
    assert "xtal_0.pdb" in open(recorded['list']).read()


def test_detect_pockets_says_so_when_the_folder_has_no_pdb(tmp_path, config):
    empty = tmp_path / "empty"
    empty.mkdir()
    args = ph.build_parser().parse_args(
        ["detect_pockets", "--infolder", str(empty), "--outfolder", str(tmp_path / "o")])
    with pytest.raises(FileNotFoundError, match="No PDB file"):
        ph.detect_pockets(args, config)


def test_find_executable_prefers_the_environment_variable(tmp_path, monkeypatch):
    monkeypatch.setenv("MYTOOL_PATH", "/somewhere/mytool")
    assert ph._find_executable("mytool", "MYTOOL_PATH") == "/somewhere/mytool"


def test_find_executable_looks_beside_the_interpreter(tmp_path, monkeypatch):
    """A tool conda-installed next to PocketHunter is found without activation."""
    bindir = tmp_path / "env" / "bin"
    bindir.mkdir(parents=True)
    tool = bindir / "obabel"
    tool.write_text("#!/bin/sh\n")
    tool.chmod(0o755)
    monkeypatch.delenv("OBABEL", raising=False)
    monkeypatch.setattr(ph.shutil, "which", lambda name: None)
    monkeypatch.setattr(ph.sys, "executable", str(bindir / "python"))
    assert ph.obabel_executable() == str(tool)


def test_obabel_executable_is_none_when_absent(monkeypatch, tmp_path):
    monkeypatch.delenv("OBABEL", raising=False)
    monkeypatch.setattr(ph.shutil, "which", lambda name: None)
    monkeypatch.setattr(ph.sys, "executable", str(tmp_path / "python"))
    assert ph.obabel_executable() is None


def test_parse_pose_affinity_reads_the_best_tagged_pose(tmp_path):
    """The score is read off the pose, so --quiet cannot hide it."""
    sdf = tmp_path / "pose.sdf"
    sdf.write_text(
        "mol\n\n\n$$$$\n"
        ">  <minimizedAffinity>\n-7.13003349\n\n"
        ">  <minimizedAffinity>\n-6.40000000\n\n"
        ">  <minimizedAffinity>\n-9.25000000\n\n")
    assert ph.parse_pose_affinity(str(sdf)) == -9.25


def test_parse_pose_affinity_without_a_pose_is_none(tmp_path):
    empty = tmp_path / "empty.sdf"
    empty.write_text("")
    assert ph.parse_pose_affinity(str(empty)) is None
    assert ph.parse_pose_affinity(str(tmp_path / "missing.sdf")) is None


def test_safe_name_strips_p2rank_padding():
    """'pocket1  ' used to become a filename with trailing spaces."""
    assert ph.safe_name("pocket1  ") == "pocket1"
    assert ph.safe_name(" odd/name:1 ") == "odd_name_1"


def test_sites_without_clusters_keep_one_site_per_pocket(tmp_path, config, monkeypatch):
    """A single-structure control must not collapse into one best number."""
    pdbs = tmp_path / "pdbs"
    pdbs.mkdir()
    (pdbs / "x_0.pdb").write_text("ATOM\nEND\n")
    ligands = tmp_path / "lig"
    ligands.mkdir()
    (ligands / "L.pdbqt").write_text("ATOM\n")
    sites = tmp_path / "pockets.csv"
    pd.DataFrame([
        {"File name": "x_0.pdb_predictions", "Frame": 0, "pocket_name": "pocket1  ",
         "score": 8.4, "probability": 0.4, "center_x": 1.0, "center_y": 2.0, "center_z": 3.0},
        {"File name": "x_0.pdb_predictions", "Frame": 0, "pocket_name": "pocket2  ",
         "score": 2.5, "probability": 0.1, "center_x": 9.0, "center_y": 9.0, "center_z": 9.0},
    ]).to_csv(sites, index=False)

    monkeypatch.setattr(ph, 'obabel_executable', lambda: None)
    monkeypatch.setattr(ph, 'smina_executable', lambda: '/bin/sh')

    def fake_dock(job):
        record = dict(job['record'])
        record.update(affinity=-5.0 if job['center_x'] == 1.0 else -4.0, status='ok')
        return record

    monkeypatch.setattr(ph, 'run_smina_job', fake_dock)
    scores, summary = ph.perform_ensemble_docking(
        str(sites), str(pdbs), str(ligands), str(tmp_path / "out"), config)
    assert sorted(scores['cluster']) == ['pocket:pocket1', 'pocket:pocket2']
    assert len(summary) == 2
