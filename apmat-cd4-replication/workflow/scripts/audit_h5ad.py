"""
workflow/scripts/audit_h5ad.py — Stage 1: H5AD audit.

Reads both H5AD files, runs apmat_cd4.io.h5ad_inventory(), and produces:
  - data/metadata/input_manifest.json  (checksums + shapes)
  - results/qc/h5ad_inventory.html     (human-readable report)
"""
import hashlib
import json
import sys
from pathlib import Path

import anndata as ad
import jinja2
import pandas as pd

sys.path.insert(0, str(Path(__file__).parents[3] / "src"))
from apmat_cd4.io import h5ad_inventory


def sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main(covid_path: str, hpv_path: str, report_path: str, manifest_path: str) -> None:
    inventories = {}
    manifest = {}

    for name, path in [("covid", covid_path), ("hpv", hpv_path)]:
        adata = ad.read_h5ad(path, backed="r")
        inv = h5ad_inventory(adata)
        adata.file.close()
        inventories[name] = inv
        manifest[name] = {
            "path": path,
            "sha256": sha256(path),
            "n_obs": inv["n_obs"],
            "n_vars": inv["n_vars"],
        }

    # Write manifest
    Path(manifest_path).parent.mkdir(parents=True, exist_ok=True)
    with open(manifest_path, "w") as fh:
        json.dump(manifest, fh, indent=2)

    # Render HTML report via Jinja2
    tmpl_str = """<!DOCTYPE html>
<html><head><title>H5AD Inventory</title>
<style>body{font-family:sans-serif;max-width:900px;margin:auto}
table{border-collapse:collapse;width:100%}
td,th{border:1px solid #ccc;padding:4px 8px;text-align:left}
th{background:#f0f0f0}</style>
</head><body>
<h1>APMAT-CD4 H5AD Inventory</h1>
{% for name, inv in inventories.items() %}
<h2>{{ name }}</h2>
<table>
<tr><th>Field</th><th>Value</th></tr>
{% for k, v in inv.items() %}
<tr><td>{{ k }}</td><td>{{ v }}</td></tr>
{% endfor %}
</table>
{% endfor %}
<h2>Input manifest</h2>
<pre>{{ manifest_json }}</pre>
</body></html>"""

    Path(report_path).parent.mkdir(parents=True, exist_ok=True)
    tmpl = jinja2.Template(tmpl_str)
    html = tmpl.render(
        inventories=inventories,
        manifest_json=json.dumps(manifest, indent=2),
    )
    with open(report_path, "w") as fh:
        fh.write(html)


if __name__ == "__main__":
    main(
        covid_path=snakemake.input.covid,  # noqa: F821
        hpv_path=snakemake.input.hpv,      # noqa: F821
        report_path=snakemake.output.report,  # noqa: F821
        manifest_path=snakemake.output.manifest,  # noqa: F821
    )
