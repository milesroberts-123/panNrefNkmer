# Sample sheets (vendored copies)

Exact copies of the sample sheets used by the workflow on Savio, committed for
provenance. The working sheets live at `config/samples_*.tsv`, which are
untracked (`.gitignore` ignores `**.tsv`; `config/sheets/*.tsv` is exempted).

Source: `/global/scratch/users/milesroberts/moi_lab_projects/panNrefNkmer/config/`
on Savio, copied 2026-12-11.

| file | runs | species | role |
|---|---|---|---|
| `samples_large.tsv` | 13,152 | 103 | high-sample-count species; drives `batch_per_species_nofilt` |
| `samples_medium.tsv` | 781 | 90 | mid-sample-count species |
| `samples_small.tsv` | 214 | 89 | low-sample-count species |

Together they name 282 species and 14,147 runs. Note that the local
`config/samples_medium.tsv` is a symlink to `config/test.tsv` (a 3-row dev
fixture), so its row count on a laptop is not the sheet's — read the copy here
instead.
