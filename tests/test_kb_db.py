"""The packaged knowledge database (DB plan Phase 6): present, read-only, consistent, and the only reference data
source prediction reads besides the engine-input files it lists."""
import sqlite3

import pytest

from predictor import kb_db, resources

pytestmark = pytest.mark.released_data


def _con():
    return sqlite3.connect(f"file:{kb_db.DB_PATH.as_posix()}?mode=ro", uri=True)


def test_database_is_shipped_and_identified():
    assert kb_db.available(), f"missing {kb_db.DB_PATH}"
    m = kb_db.meta()
    for k in ("database_release", "canonical_dump_sha256", "stage", "ladder_prereg_sha256", "consumed_from_rio_commit"):
        assert m.get(k), f"database_meta lacks {k}"


def test_connection_is_read_only():
    con = kb_db.connect()
    with pytest.raises(sqlite3.OperationalError):
        con.execute("CREATE TABLE x (a)")


def test_foreign_keys_and_policies():
    con = _con()
    assert con.execute("PRAGMA foreign_key_check").fetchall() == []
    pol = {(c, s) for c, s in con.execute("SELECT consumer, setting FROM policy")}
    for need in [("literature_lane", "index_variant"), ("literature_lane", "self_exclusion"),
                 ("tf_reference", "variant"), ("curated_binders", "derived_ion_votes")]:
        assert need in pol, f"policy row missing: {need}"


def test_every_consumed_artifact_reconstructs():
    blobs = kb_db.family_kb_blobs()
    assert len(blobs) == 12 and sum(len(b["clusters"]) for b in blobs.values()) == 71
    assert len(kb_db.label_override_rows()) == 71
    assert len(kb_db.accession_map()) > 280_000
    assert kb_db.seed_tables()["_MERR_TABLE"] and kb_db.manual_ions()
    assert len(kb_db.all_tfs()) >= 300 and kb_db.pfam_to_family()
    assert kb_db.operator_index().get("by_family")


def test_every_claim_is_sourced_and_ranked():
    con = _con()
    assert con.execute("SELECT count(*) FROM evidence WHERE source_id IS NULL").fetchone()[0] == 0
    ranks = {r[0] for r in con.execute("SELECT DISTINCT rank FROM operator_site")}
    assert ranks <= {"S1", "S2", "S3", "S4", "S5"}
    bad = con.execute("SELECT count(*) FROM evidence WHERE claim_type = 'metal_binding' AND rank NOT IN "
                      "('B1','B2','B3','B4','derived')").fetchone()[0]
    assert bad == 0


def test_holdout_is_stored_and_inactive_in_production():
    con = _con()
    row = con.execute("SELECT active_in_production FROM holdout_set WHERE holdout_id = 'salmonella_osman2019'").fetchone()
    assert row is not None and row[0] == 0
    assert con.execute("SELECT count(*) FROM operator_site WHERE holdout_id = 'salmonella_osman2019'").fetchone()[0] > 0


def test_legacy_reference_json_is_gone():
    """These now live in the database; a stale copy in the package would be a second source of truth."""
    for rel in ("refs/all_tfs.json", "refs/operators_by_family.json", "refs/pfam_to_family.json",
                "ssn/database/cluster_inducer_table.json", "ssn/database/accession_to_cluster.json"):
        assert not (resources.DATA_DIR / rel).exists(), f"{rel} should not ship beside the database"
    assert not list((resources.REFS_DIR / "family_kb").glob("*.json"))
    assert not list(resources.SSN_DATABASE.glob("curated_binders_*.json"))


def test_an_active_holdout_reaches_no_consumer(monkeypatch):
    """C2/C6: switching a holdout on removes its sequence groups from every consumer; off, they return."""
    held_tfs = {"EmrR_Q7CPY9", "RamR_A0A0F6AY66", "RipR_H9L457"}     # Salmonella TFs in the TF reference
    assert held_tfs <= set(kb_db.all_tfs("shipped"))
    monkeypatch.setenv("PREDICTOR_HOLDOUTS", "salmonella_osman2019")
    kb_db.clear_caches()
    try:
        md5s, sites = kb_db._held(kb_db.active_holdouts())
        assert md5s and sites
        assert not held_tfs & set(kb_db.all_tfs("shipped"))
        assert not held_tfs & {t for t, _ in kb_db.all_tfs_fasta("shipped")}
        for variant in ("legacy_v0", "s1s2_v1", "s1s2_v2"):
            idx = kb_db.operator_index(variant)
            pooled = {x.upper() for seqs in idx["by_family"].values() for x in seqs}
            assert not (pooled & sites), f"{variant}: a held-out-only site is still in the lane's pool"
    finally:
        monkeypatch.delenv("PREDICTOR_HOLDOUTS")
        kb_db.clear_caches()
    assert held_tfs <= set(kb_db.all_tfs("shipped"))
