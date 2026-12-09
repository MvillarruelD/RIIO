"""kb_db -- read-only access to the packaged knowledge database, ``data/riio_kb.sqlite``.

One database feeds every reference lookup prediction makes: clade anchors, clade labels, the SSN
accession map, curated binders, the TF reference metadata, the Pfam vocabulary and the literature lane's
operator index. It is built by the analysis repository's ``family_kb/db_phase6/build_riio_db.py``; only that
builder writes it, and this module never does.

Each loader below returns exactly the object the former JSON artifact gave ``json.loads`` -- same keys,
same order, same types -- so switching a consumer to the database changes nothing it computes. Where a
consumer has more than one version of its input, the database's ``policy`` table names the one it reads
(for example the literature lane's operator index: today's, or the tier A/B one).

Every claim behind these records -- sources, citations, the evidence rank on the pre-registered ladder,
SSN clades -- lives in the same file (tables ``source``, ``citation``, ``evidence``, ``operator_site``,
``protein_clade``); ``query`` helpers expose them for reports.

``PREDICTOR_KB_DB`` overrides the path (benchmarks compare database builds without reinstalling).
"""
from __future__ import annotations

import copy
import functools
import json
import os
import sqlite3
import threading
from pathlib import Path

from predictor import resources

DB_PATH = Path(os.environ.get("PREDICTOR_KB_DB", resources.DATA_DIR / "riio_kb.sqlite")).expanduser().resolve()
_LOCAL = threading.local()


def available() -> bool:
    return DB_PATH.is_file()


def connect() -> sqlite3.Connection:
    """A read-only, immutable connection (one per thread; safe across worker processes)."""
    con = getattr(_LOCAL, "con", None)
    if con is None:
        uri = f"file:{DB_PATH.as_posix()}?mode=ro&immutable=1"
        con = sqlite3.connect(uri, uri=True, check_same_thread=False)
        con.execute("PRAGMA query_only = ON")
        _LOCAL.con = con
    return con


def _rows(sql: str, args=()) -> list[sqlite3.Row]:
    con = connect()
    con.row_factory = sqlite3.Row
    try:
        return con.execute(sql, args).fetchall()
    finally:
        con.row_factory = None


def _j(v):
    return None if v is None else json.loads(v)


def _assemble(row: sqlite3.Row, *, json_cols=(), bool_cols=(), extra: dict | None = None) -> dict:
    """Rebuild one record in its recorded key order. `extra` supplies keys held in child tables."""
    out = {}
    for k in json.loads(row["field_order"]):
        if extra is not None and k in extra:
            out[k] = extra[k]
        elif k in json_cols:
            out[k] = _j(row[k])
        elif k in bool_cols:
            out[k] = None if row[k] is None else bool(row[k])
        else:
            out[k] = row[k]
    return out


# --------------------------------------------------------------------------- policy and identity
@functools.lru_cache(maxsize=None)
def policy(consumer: str, setting: str, default: str | None = None) -> str | None:
    r = _rows("SELECT value FROM policy WHERE consumer = ? AND setting = ?", (consumer, setting))
    return r[0]["value"] if r else default


@functools.lru_cache(maxsize=1)
def meta() -> dict:
    return {r["key"]: r["value"] for r in _rows("SELECT key, value FROM database_meta")}


# --------------------------------------------------------------------------- holdouts (circularity rules C2, C6)
def active_holdouts() -> tuple[str, ...]:
    """Holdout sets in force: those the database marks active in production, plus any named in
    PREDICTOR_HOLDOUTS (comma-separated; a benchmark switches its own holdout on). While a holdout is
    active, every consumer below leaves out its sequence groups."""
    names = {h.strip() for h in os.environ.get("PREDICTOR_HOLDOUTS", "").split(",") if h.strip()}
    if available():
        names |= {r["holdout_id"] for r in _rows("SELECT holdout_id FROM holdout_set WHERE active_in_production = 1")}
    return tuple(sorted(names))


@functools.lru_cache(maxsize=None)
def _held(holdouts: tuple) -> tuple:
    """(sequence groups, site sequences recorded ONLY through the holdout) of the given holdout sets."""
    if not holdouts:
        return frozenset(), frozenset()
    q = ",".join("?" * len(holdouts))
    md5s = frozenset(r["seq_md5"] for r in _rows(
        f"SELECT seq_md5 FROM holdout_member WHERE holdout_id IN ({q}) AND seq_md5 IS NOT NULL", holdouts))
    sites = frozenset(r["s"] for r in _rows(
        f"SELECT DISTINCT upper(sequence) AS s FROM operator_site WHERE holdout_id IN ({q}) AND upper(sequence) "
        "NOT IN (SELECT upper(sequence) FROM operator_site WHERE holdout_id IS NULL)", holdouts))
    return md5s, sites


def held_out_anchor_accessions() -> list:
    """Accessions of anchors whose sequence group is in an active holdout (family_kb leaves them out and
    recomputes the clade's tier, exactly as a leave-N-out does)."""
    md5s, _ = _held(active_holdouts())
    if not md5s:
        return []
    return [r["accession"] for r in _rows("SELECT accession, seq_md5 FROM kb_anchor WHERE anchor_set = ?",
                                          (_anchor_set(),)) if r["seq_md5"] in md5s]


def _seq_md5(seq):
    if not seq:
        return None
    import hashlib
    return hashlib.md5("".join(str(seq).split()).upper().rstrip("*").encode()).hexdigest()


# --------------------------------------------------------------------------- anchors (was refs/family_kb/*.json)
def family_kb_blobs(anchor_set: str | None = None) -> dict[str, dict]:
    """{family_tag: blob} exactly as the former refs/family_kb/<TAG>.json files (a fresh copy per call,
    as json.loads gave)."""
    return copy.deepcopy(_family_kb_blobs(anchor_set or _anchor_set()))


def _anchor_set() -> str:
    """The anchor set the pipeline reads: `shipped` (release 0.3.0) or `expanded` (every well-characterised member)."""
    return policy("clade_anchors", "set", "shipped")


@functools.lru_cache(maxsize=None)
def _family_kb_blobs(anchor_set: str) -> dict[str, dict]:
    accs: dict[int, list] = {}
    for r in _rows("SELECT anchor_id, accession FROM kb_anchor_accession ORDER BY anchor_id, ord"):
        accs.setdefault(r["anchor_id"], []).append(r["accession"])
    anchors: dict[str, list] = {}
    for r in _rows("SELECT * FROM kb_anchor WHERE anchor_set = ? ORDER BY cluster_id, ord", (anchor_set,)):
        anchors.setdefault(r["cluster_id"], []).append(
            _assemble(r, extra={"accessions": accs.get(r["anchor_id"], [])}))
    clusters: dict[str, dict] = {}
    for r in _rows("SELECT * FROM kb_cluster WHERE anchor_set = ? ORDER BY family_tag, ord", (anchor_set,)):
        clusters.setdefault(r["family_tag"], {})[r["cluster_id"]] = _assemble(
            r, bool_cols=("conflict",), extra={"anchors": anchors.get(r["cluster_id"], [])})
    out = {}
    for r in _rows("SELECT * FROM kb_family WHERE anchor_set = ? ORDER BY ord", (anchor_set,)):
        out[r["family_tag"]] = _assemble(r, extra={"clusters": clusters.get(r["family_tag"], {})})
    return out


# --------------------------------------------------------------------------- clade labels
def label_override_rows() -> list[dict]:
    """The former ssn/database/cluster_inducer_table.json rows (fresh copy per call)."""
    return copy.deepcopy(_label_override_rows())


@functools.lru_cache(maxsize=1)
def _label_override_rows() -> list[dict]:
    return [_assemble(r, json_cols=("annotation_sources", "mining", "pdb_refs", "structural_site", "label_correction"),
                      bool_cols=("is_metal",))
            for r in _rows("SELECT * FROM clade_label_override ORDER BY ord")]


@functools.lru_cache(maxsize=1)
def seed_tables() -> dict:
    """The clade-label seed tables that lived in ssn_clusters.py, as the same dict/tuple structures."""
    out = {"_MERR_TABLE": {}, "_ARSR_TABLE": {}, "_FUR_TABLE": {}, "_NEW_TABLES": {}}
    for r in _rows("SELECT * FROM clade_label_seed ORDER BY ord"):
        key, tup = json.loads(r["code_key"]), tuple(json.loads(r["tuple_json"]))
        if r["code_table"] == "_NEW_TABLES":
            out["_NEW_TABLES"].setdefault(r["family"], {})[key] = tup
        else:
            out[r["code_table"]][key] = tup
    out |= {r["name"]: r["value"] for r in _rows("SELECT name, value FROM clade_label_constant")}
    return out


def accession_map() -> dict[str, str]:
    """The former ssn/database/accession_to_cluster.json (member accession -> clade); a fresh dict per call."""
    return dict(_accession_map())


@functools.lru_cache(maxsize=1)
def _accession_map() -> dict[str, str]:
    con = connect()
    return dict(con.execute("SELECT accession, cluster_id FROM accession_cluster ORDER BY ord").fetchall())


# --------------------------------------------------------------------------- curated binders
def curated_binders(family_tag: str) -> list[dict]:
    """The former ssn/database/curated_binders_<TAG>.json rows (fresh dicts: callers annotate them)."""
    rows = [_assemble(r, json_cols=("pdb", "pubmed", "ion_alternatives"))
            for r in _rows("SELECT * FROM binder WHERE family_tag = ? ORDER BY ord", (family_tag,))]
    md5s, _ = _held(active_holdouts())                   # C2/C6: an active holdout leaves its proteins out
    return [r for r in rows if _seq_md5(r.get("seq")) not in md5s] if md5s else rows


def has_binders(family_tag: str) -> bool:
    return bool(_rows("SELECT 1 FROM binder WHERE family_tag = ? LIMIT 1", (family_tag,)))


@functools.lru_cache(maxsize=1)
def manual_ions() -> dict[str, dict]:
    return {r["acc"]: {"ion": r["ion"], "why": r["why"]} for r in _rows("SELECT * FROM binder_manual_ion")}


@functools.lru_cache(maxsize=1)
def derived_binder_accessions() -> frozenset:
    """Binders whose ion restates an anchor record (C3): recorded on the ladder as `derived`."""
    return frozenset(r["subject_id"].split(":", 1)[1] for r in _rows(
        "SELECT subject_id FROM evidence WHERE claim_type = 'metal_binding' AND subject_kind = 'binder' "
        "AND rank = 'derived'"))


# --------------------------------------------------------------------------- TF reference + vocabulary
def all_tfs(variant: str | None = None) -> dict[str, dict]:
    """The former refs/all_tfs.json ({tf_id: metadata}), in the version `policy` names (fresh copy)."""
    variant = variant or policy("tf_reference", "variant", "shipped")
    out = copy.deepcopy(_all_tfs(variant))
    gone = _held_tf_ids(variant, active_holdouts())     # C2/C6
    return {k: v for k, v in out.items() if k not in gone} if gone else out


@functools.lru_cache(maxsize=None)
def _held_tf_ids(variant: str, holdouts: tuple) -> frozenset:
    md5s, _ = _held(holdouts)
    if not md5s:
        return frozenset()
    return frozenset(r["tf_id"] for r in _rows("SELECT tf_id, seq_md5 FROM tf_reference WHERE variant = ?", (variant,))
                     if r["seq_md5"] in md5s)


@functools.lru_cache(maxsize=None)
def _all_tfs(variant: str) -> dict[str, dict]:
    return {r["tf_id"]: _assemble(r, json_cols=("pfam",))
            for r in _rows("SELECT * FROM tf_reference WHERE variant = ? ORDER BY ord", (variant,))}


def all_tfs_fasta(variant: str | None = None) -> list[tuple[str, str]]:
    variant = variant or policy("tf_reference", "variant", "shipped")
    gone = _held_tf_ids(variant, active_holdouts())     # C2/C6
    return [(r["tf_id"], r["sequence"]) for r in _rows(
        "SELECT tf_id, sequence FROM tf_reference WHERE variant = ? AND sequence IS NOT NULL ORDER BY ord", (variant,))
        if r["tf_id"] not in gone]


@functools.lru_cache(maxsize=1)
def pfam_to_family() -> dict[str, str]:
    con = connect()
    return dict(con.execute("SELECT key, family FROM pfam_family ORDER BY ord").fetchall())


# --------------------------------------------------------------------------- the literature lane's index
def operator_index(variant: str | None = None) -> dict:
    """See _operator_index; a fresh copy per call, as json.loads gave."""
    out = copy.deepcopy(_operator_index(variant or policy("literature_lane", "index_variant", "legacy_v0")))
    md5s, sites = _held(active_holdouts())              # C2/C6
    if not md5s and not sites:
        return out
    from collections import Counter
    meta = out.get("tf_meta") or {}
    drop_tf = {t for t, m in meta.items() if m.get("seq_md5") in md5s}
    removed = Counter(x for t in drop_tf for x in out["by_tf"].get(t, []))
    for t in drop_tf:
        out["by_tf"].pop(t, None)
    for fam, seqs in out["by_family"].items():
        rm, kept = Counter(removed), []
        for x in seqs:
            if rm[x]:
                rm[x] -= 1
            elif x.upper() not in sites:
                kept.append(x)
        out["by_family"][fam] = kept
    for t in list(out["by_tf"]):
        out["by_tf"][t] = [x for x in out["by_tf"][t] if x.upper() not in sites]
    return out


@functools.lru_cache(maxsize=None)
def _operator_index(variant: str) -> dict:
    """The former refs/operators_by_family.json ({"by_family", "by_tf"}), in the version `policy` names.
    The tier A/B version also carries `tf_meta` (family, UniProt and sequence identity per TF id)."""
    out = {"by_family": {}, "by_tf": {}}
    for r in _rows("SELECT scope, key, sequence FROM operator_index WHERE variant = ? ORDER BY scope, key_ord, ord",
                   (variant,)):
        out["by_family" if r["scope"] == "family" else "by_tf"].setdefault(r["key"], []).append(r["sequence"])
    meta_rows = _rows("SELECT * FROM operator_index_tf_meta WHERE variant = ?", (variant,))
    if meta_rows:
        out["tf_meta"] = {r["tf_id"]: {"family": r["family"], "uniprot": r["uniprot"],
                                       "protein_sha16": r["protein_sha16"], "seq_md5": r["seq_md5"]}
                          for r in meta_rows}
    return out


# --------------------------------------------------------------------------- provenance queries (reports)
def sources_for_clade(cluster_id: str) -> list[dict]:
    """The sources, ranks and citations behind a clade's anchors and label (for bundles and reports)."""
    rows = _rows(
        "SELECT e.claim_type, e.subject_id, e.value, e.rank, e.source_id, e.source_record, e.citation_id, "
        "c.pmid, c.doi, c.citation_level FROM evidence e LEFT JOIN citation c ON c.citation_id = e.citation_id "
        "WHERE (e.subject_kind = 'anchor' AND e.subject_id IN "
        "       (SELECT ? || ':' || COALESCE(seq_md5, accession) FROM kb_anchor WHERE cluster_id = ? AND anchor_set = ?)) "
        "   OR (e.subject_kind = 'clade' AND e.subject_id = ?) "
        "ORDER BY e.claim_type, e.rank, e.subject_id", (cluster_id, cluster_id, _anchor_set(), cluster_id))
    return [dict(r) for r in rows]


def source_catalogue() -> list[dict]:
    return [dict(r) for r in _rows("SELECT * FROM source ORDER BY source_id")]


def clear_caches() -> None:
    for f in (policy, meta, _family_kb_blobs, _label_override_rows, seed_tables, _accession_map,
              manual_ions, derived_binder_accessions, _all_tfs, pfam_to_family, _operator_index, _held,
              _held_tf_ids):
        f.cache_clear()
    con = getattr(_LOCAL, "con", None)
    if con is not None:
        con.close()
        _LOCAL.con = None


# --------------------------------------------------------------------------- credits (DB plan Phase 7)
def bundle_credits(cluster_id: str | None, family: str | None = None, *, max_records: int = 60) -> dict:
    """What a bundle records about the reference data behind it: the database release, the policies in
    force, and the sources, ranks and citations behind the query's clade (anchors and label) and the
    literature lane's family pool. Never raises: a run must not fail on its credits."""
    try:
        m = meta()
        out = {"database": {"file": DB_PATH.name, "release": m.get("database_release"), "stage": m.get("stage"),
                            "canonical_dump_sha256": m.get("canonical_dump_sha256"), "built": m.get("built")},
               "policy": {f"{r['consumer']}.{r['setting']}": r["value"]
                          for r in _rows("SELECT consumer, setting, value FROM policy ORDER BY consumer, setting")},
               "clade": cluster_id, "clade_evidence": [], "literature_lane": None, "sources": []}
        used = set()
        if cluster_id:
            seen = set()
            for r in sources_for_clade(cluster_id):
                key = (r["claim_type"], r["value"], r["rank"], r["source_id"], r["pmid"], r["doi"], r["source_record"])
                if key in seen:
                    continue
                seen.add(key)
                used.add(r["source_id"])
                out["clade_evidence"].append({
                    "claim": r["claim_type"], "subject": r["subject_id"], "value": r["value"], "rank": r["rank"],
                    "source": r["source_id"], "record": r["source_record"],
                    "citation": (f"PMID:{r['pmid']}" if r["pmid"] else (f"doi:{r['doi']}" if r["doi"] else r["citation_id"])),
                    "citation_level": r["citation_level"]})
                if len(out["clade_evidence"]) >= max_records:
                    out["clade_evidence_truncated"] = True
                    break
        if family:
            variant = policy("literature_lane", "index_variant", "legacy_v0")
            lane = {"index_variant": variant, "family": family,
                    "self_exclusion": policy("literature_lane", "self_exclusion", "name")}
            if variant.startswith("s1s2_"):                   # every tier A/B index version
                rows = _rows("SELECT source_id, rank, count(*) AS n FROM operator_site WHERE family = ? AND rank IN "
                             "('S1','S2') AND holdout_id IS NULL GROUP BY source_id, rank ORDER BY source_id, rank", (family,))
                lane["sites_by_source_and_rank"] = {f"{r['source_id']}:{r['rank']}": r["n"] for r in rows}
                used |= {r["source_id"] for r in rows}
            out["literature_lane"] = lane
        out["sources"] = [{"source": r["source_id"], "name": r["name"], "licence": r["licence"],
                           "redistribution": r["redistribution"]}
                          for r in source_catalogue() if r["source_id"] in used]
        return out
    except Exception as exc:                                     # noqa: BLE001
        return {"error": f"{type(exc).__name__}: {exc}"}
