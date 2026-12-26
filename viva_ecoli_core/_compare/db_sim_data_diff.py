"""Diff an ecoli-core parameter DB against a reference ``SimulationDataEcoli``.

Answers, config-by-config and legibly: *does ecoli-core's parameter DB hold the
same parameters as a reference sim_data object (e.g. v2ecoli's)?*

Unlike :func:`viva_ecoli_core.paramdb.equivalence.assert_configs_equal` (a
fail-fast gate that raises on the first differing key-path), this module is a
REPORTING layer: it runs the same deep comparator over every cached config,
collects a pass/fail + first-diff localization for each, and renders a human
report (text or HTML). It is the grounding gate for streamlining ecoli-core
against v2ecoli: if a simplification changes a stored parameter, the report
names the config and the key-path.

The deep comparator (Unum/pint/sparse/ndarray/callable/object aware) and the
cached-config list are reused verbatim from
:mod:`viva_ecoli_core.paramdb.equivalence`.
"""
from __future__ import annotations

import html as _html
from dataclasses import dataclass, field

from viva_ecoli_core.paramdb.equivalence import (
    all_cached_config_names,
    assert_configs_equal,
    live_loader,
)


@dataclass
class ConfigDiff:
    """Per-config result: whether the DB's value matches the reference, and —
    when it does not — the first differing key-path (``detail``)."""

    name: str
    match: bool
    detail: str = ""


@dataclass
class DiffReport:
    """All per-config results from one DB-vs-sim_data comparison."""

    diffs: list[ConfigDiff] = field(default_factory=list)
    db_label: str = "db"
    ref_label: str = "reference"

    @property
    def n_total(self) -> int:
        return len(self.diffs)

    @property
    def n_match(self) -> int:
        return sum(1 for d in self.diffs if d.match)

    @property
    def n_mismatch(self) -> int:
        return sum(1 for d in self.diffs if not d.match)

    @property
    def all_match(self) -> bool:
        return self.n_mismatch == 0 and self.n_total > 0

    def mismatches(self) -> list[ConfigDiff]:
        return [d for d in self.diffs if not d.match]


def _one_config(db_loader, ref_loader, name: str) -> ConfigDiff:
    """Compare a single named config. A failure to LOAD either side (missing
    config, loader error) is itself a mismatch — never a crash."""
    try:
        db_val = db_loader.get_config_by_name(name)
    except Exception as e:  # noqa: BLE001 - a config the DB cannot serve is a mismatch
        return ConfigDiff(name, False, f"db could not serve config: {type(e).__name__}: {e}")
    try:
        ref_val = ref_loader.get_config_by_name(name)
    except Exception as e:  # noqa: BLE001
        return ConfigDiff(name, False, f"reference could not serve config: {type(e).__name__}: {e}")
    try:
        assert_configs_equal(ref_val, db_val, name=name)
    except AssertionError as e:
        return ConfigDiff(name, False, str(e))
    except Exception as e:  # noqa: BLE001 - a comparator crash is a mismatch, never aborts the report
        return ConfigDiff(name, False, f"comparison raised: {type(e).__name__}: {e}")
    return ConfigDiff(name, True, "")


def diff_configs(db_loader, ref_loader, *, config_names=None) -> DiffReport:
    """Compare cached configs between ``db_loader`` and ``ref_loader``.

    Both arguments need only a ``get_config_by_name(name)`` method. ``config_names``
    defaults to the engine's canonical cached-config list
    (:func:`all_cached_config_names`); a config outside that list is compared only
    when named explicitly. Returns a :class:`DiffReport` with one
    :class:`ConfigDiff` per name, in order.
    """
    names = list(config_names) if config_names is not None else all_cached_config_names()
    report = DiffReport(
        db_label=getattr(db_loader, "_diff_label", "db"),
        ref_label=getattr(ref_loader, "_diff_label", "reference"),
    )
    for name in names:
        report.diffs.append(_one_config(db_loader, ref_loader, name))
    return report


def diff_db_vs_bundle(
    *, db_dir, bundle_dir, materialize_into=None, config_names=None
) -> DiffReport:
    """Diff an ecoli-core parameter DB against the sim_data in ``bundle_dir``
    (a dir holding ``simData.cPickle``).

    ``db_dir`` names the parameter DB to test. If it is ``None`` and
    ``materialize_into`` is given, a DB is first materialized from the bundle's
    own sim_data into that dir (the round-trip-fidelity grounding: the DB *must*
    then reproduce every config of its source).
    """
    from viva_ecoli_core.library.sim_data import LoadSimData

    from viva_ecoli_core._compare.legacy_sim_data_alias import install_v2ecoli_alias

    # The reference simData.cPickle may name legacy (v2ecoli) modules; make them
    # resolve so it unpickles outside pytest (CLI / streamlining gate).
    install_v2ecoli_alias()

    ref_loader = live_loader(str(bundle_dir))
    ref_loader._diff_label = f"sim_data @ {bundle_dir}"

    if db_dir is None:
        if materialize_into is None:
            raise ValueError("diff_db_vs_bundle needs either db_dir or materialize_into")
        from viva_ecoli_core.paramdb.materialize import materialize_param_db

        build_params = {
            "mode": "full", "rnaseq_source": "reference", "rnaseq_cross_fill": True,
            "operons_on": True, "condition": None, "fixed_media": None, "seed": 0,
        }
        db_path = materialize_param_db(ref_loader.sim_data, materialize_into,
                                       build_params=build_params)
        db_dir = str(db_path)

    db_loader = LoadSimData.from_param_db(str(db_dir))
    db_loader._diff_label = f"param DB @ {db_dir}"
    return diff_configs(db_loader, ref_loader, config_names=config_names)


def render_text(report: DiffReport) -> str:
    """One-line summary plus a MISMATCH block naming each differing config."""
    lines = [
        f"DB-vs-sim_data config diff: {report.n_match}/{report.n_total} configs "
        f"match ({report.n_mismatch} mismatch)",
        f"  db:        {report.db_label}",
        f"  reference: {report.ref_label}",
    ]
    bad = report.mismatches()
    if bad:
        lines.append("MISMATCH:")
        for d in bad:
            lines.append(f"  {d.name}: {d.detail}")
    elif report.all_match:
        lines.append("ALL CONFIGS MATCH")
    else:
        lines.append("NO CONFIGS COMPARED")
    return "\n".join(lines)


def render_html(report: DiffReport, *, title: str = "DB vs v2ecoli sim_data") -> str:
    """A self-contained, legible HTML report: summary banner + per-config table."""
    ok = report.all_match
    banner_bg = "#065f46" if ok else "#7f1d1d"
    banner = (f"{report.n_match}/{report.n_total} cached configs match"
              + ("" if ok else f" — {report.n_mismatch} MISMATCH"))

    rows = []
    for d in report.diffs:
        if d.match:
            badge = '<span style="color:#059669;font-weight:600">MATCH</span>'
            detail = ""
        else:
            badge = '<span style="color:#dc2626;font-weight:600">MISMATCH</span>'
            detail = _html.escape(d.detail)
        rows.append(
            f'<tr><td style="font-family:ui-monospace,monospace">{_html.escape(d.name)}</td>'
            f'<td>{badge}</td>'
            f'<td style="font-family:ui-monospace,monospace;font-size:12px;color:#991b1b">{detail}</td></tr>'
        )

    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{_html.escape(title)}</title>
<style>
 body {{ font-family: ui-sans-serif, system-ui, -apple-system, sans-serif; margin: 0; background:#f8fafc; color:#0f172a; }}
 .wrap {{ max-width: 980px; margin: 0 auto; padding: 24px; }}
 h1 {{ font-size: 20px; margin: 0 0 4px; }}
 .sub {{ color:#64748b; font-size: 13px; margin-bottom: 16px; }}
 .banner {{ background:{banner_bg}; color:#fff; padding:14px 18px; border-radius:10px; font-size:16px; font-weight:600; margin-bottom:18px; }}
 .meta {{ font-size:12px; color:#475569; margin-bottom:14px; line-height:1.5; }}
 table {{ border-collapse: collapse; width:100%; background:#fff; border-radius:10px; overflow:hidden; box-shadow:0 1px 2px rgba(0,0,0,.06); }}
 th, td {{ text-align:left; padding:8px 12px; border-bottom:1px solid #e2e8f0; vertical-align:top; }}
 th {{ background:#f1f5f9; font-size:12px; text-transform:uppercase; letter-spacing:.04em; color:#475569; }}
 tr:last-child td {{ border-bottom:none; }}
</style></head><body><div class="wrap">
<h1>{_html.escape(title)}</h1>
<div class="sub">Config-by-config comparison of ecoli-core's parameter DB against a reference SimulationDataEcoli.</div>
<div class="banner">{_html.escape(banner)}</div>
<div class="meta">
  <div><b>DB:</b> {_html.escape(report.db_label)}</div>
  <div><b>Reference:</b> {_html.escape(report.ref_label)}</div>
</div>
<table><thead><tr><th>Config</th><th>Result</th><th>First difference</th></tr></thead>
<tbody>{''.join(rows)}</tbody></table>
</div></body></html>"""


def _main(argv=None) -> int:
    import argparse

    p = argparse.ArgumentParser(description="Diff an ecoli-core parameter DB against a "
                                            "reference SimulationDataEcoli (e.g. v2ecoli's).")
    p.add_argument("--db", help="parameter DB dir to test (omit with --materialize-from to "
                                "round-trip the reference's own sim_data)")
    p.add_argument("--reference", required=True,
                   help="dir holding the reference simData.cPickle (e.g. v2ecoli out/cache)")
    p.add_argument("--materialize-from", metavar="DIR",
                   help="when --db is omitted, materialize a DB from the reference into DIR")
    p.add_argument("--html", help="write an HTML report to this path")
    p.add_argument("--title", default="ecoli-core param DB vs v2ecoli sim_data")
    args = p.parse_args(argv)

    report = diff_db_vs_bundle(db_dir=args.db, bundle_dir=args.reference,
                               materialize_into=args.materialize_from)
    print(render_text(report))
    if args.html:
        with open(args.html, "w") as fh:
            fh.write(render_html(report, title=args.title))
        print(f"\nHTML report: {args.html}")
    return 0 if report.all_match else 1


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(_main())
