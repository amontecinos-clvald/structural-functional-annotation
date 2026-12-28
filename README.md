# Structural and functional annotation | P08

Independent synthetic tests of repeat discovery, repeat masking, CDS extraction, translation and protein similarity; separate public biological controls for gene prediction and functional annotation.

## Observed results

| Test | Result |
|---|---|
| RepeatMasker known library | 12/12 inserted intervals; 5760/5760 truth bases recovered |
| RepeatScout + remasking | 17998 true-positive bases, 0 false-positive bases, 2 false negatives |
| CDS translation | 4/4 exact |
| DIAMOND | 4/4 expected full-length hits |
| BRAKER3 official fixture | 260 gene records, 289 transcript records, 1537 CDS records |
| eggNOG-mapper 2.1.13 | 6/6 public proteins with functional fields |
| InterProScan | 0 observed Pfam hits; not validated |

![Repeat recovery](figures/repeat_recovery.svg)

## Reproduce

Requires Python 3, Conda environments `repeticiones` (RepeatMasker), `repeatscout`, `annot_env` (DIAMOND/InterProScan), and `braker3`. Names are local aliases; adjust to your installation.

```bash
python3 scripts/benchmark.py --self-test
python3 scripts/advanced.py --self-test
python3 scripts/benchmark.py --env-root /path/to/envs --out results --threads 4
python3 scripts/advanced.py --env-root /path/to/envs --out results --threads 4 --public-controls
```

The last command downloads the official BRAKER example and public yeast proteome (sources and observed hashes in `evidence/public_sources.tsv`); no sequences are distributed. For eggNOG, download the public proteome from the recorded URL, verify its hash and select the exact accessions: `python3 scripts/select_public_controls.py yeast.faa.gz controls.faa`. Activate eggNOG-mapper with compatible databases and run `bash scripts/run_eggnog.sh controls.faa /path/to/database results/eggnog`. Cite eggNOG-mapper: https://doi.org/10.1093/molbev/msab293.

## Limitations

Known-library repeat recovery is sensitivity, not specificity. BRAKER3 is an integration test (114 training genes, below 600 recommended), not accuracy validation. The original protein-family selection labels are unverified; exact accessions and observed eggNOG outputs are retained, without claiming functional accuracy. InterProScan yielded no hits even on the attempted controls; not a verified positive-control benchmark. Scripts reproduce successful components with corrected environment aliases; the repackaged drivers were self-tested, not externally rerun. Raw logs and all sequence files remain local. See [evidence](evidence/) and [contributors](CONTRIBUTORS.md).
