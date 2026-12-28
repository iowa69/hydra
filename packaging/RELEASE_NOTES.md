**This is a beta.** The known issues below are still to be fixed.

One release for every platform: the Windows application and the `hydra` command now come from one repository, with one version number and one analysis engine.

| For | File |
|---|---|
| **Windows** | `HYDRA-Win-windows-x64.zip`: unzip into a folder you can write to (not Program Files), double-click `HYDRA-Win.exe`. [Guide](https://github.com/iowa69/hydra/blob/v1.5.0beta/docs/windows.md) |
| **Linux and macOS** | `hydra_amr-1.5.0b0-py3-none-any.whl`: the `hydra` command. [Install](https://github.com/iowa69/hydra/blob/v1.5.0beta/README.md#install) |
| **Source** | `hydra_amr-1.5.0b0.tar.gz` |

`SHA256SUMS.txt` lists the checksum of each file.

**What's new since 1.4.0**

- **HYDRA-Win moved here** from its own repository, and its version number follows Hydra's: 1.5.0 comes after HYDRA-Win 0.7.0. Databases an earlier HYDRA-Win downloaded are reused.
- **The `hydra` command now uses the engine HYDRA-Win corrected**, so its results change. Genes are named and counted by AMRFinderPlus's own rules, an allele name needs an exact match, and several wrong calls are fixed. [Every change, with its reason](https://github.com/iowa69/hydra/blob/v1.5.0beta/docs/engine-changes.txt). The performance figures in the README were measured with 1.4.0 and have not been re-run.
- **VFDB comes with Hydra** (the files of 25 December 2026), because its site now refuses automated downloads. The core set stays the default; the full set, with predicted genes, is optional in the `hydra` command: `hydra db download vfdb_full`, then `-d vfdb_full`.

**Fixed**

- About 120 VFDB genes were reported by record number (`VFG037231`) instead of by name (*basI*). Virulence hits now also carry their factor and category.
- Protein databases installed by an older version kept lengths that were slightly too long, so a complete gene could read as partial. HYDRA-Win's repair looked in the wrong folder; the `hydra` command now tells you to run `hydra db update protein`.
- Heatmaps in the HTML report were not clustered.
- If a file disappeared before a run, one genome's results could appear on another genome's row.
- Files with the same name, such as the `contigs.fasta` SPAdes writes for every sample, came out as `contigs`, `contigs_2`, `contigs_3`, and nothing said which sample was which. They are now named after their folders: `S1_contigs`, `S2_contigs`. A unique file name stays as it is, but one of more than 100 characters now loses its middle instead of its end, where the sample number often is.
- A different assembly with the same file name, or a second window using the same results folder, replaced an earlier report without a word. A report is now only replaced by a new run of the same file, and `hydra-win-source.txt` beside it holds the full path of that file. Reports made before 1.5.0 do not say which file they came from, so the first re-run into an old results folder gets a new name.
- A genome's workbook left open in Excel made its finished analysis count as failed. It now goes into `Cumulative_results.xlsx`, and the window says which workbook was not saved.
- An interrupted first start left incomplete databases that were never repaired, and genomes could then get a false "novel ST". The copy now finishes at the next start. After an upgrade, the new version's databases replace older ones; CARD and the other databases downloaded on your PC are kept.
- The Databases window called a database complete when part of it was missing, such as *spa*. It now names the missing part, and **Retry** is available for it. Genomes can be added while databases download, and importing waits until a download or an analysis has finished.
- The block page of a web filter could be stored as the *spa* database, and the report then said the genome had no *spa* type. Downloads are now checked for real data, and a page stored earlier is noticed and downloaded again. For *H. influenzae* only the missing capsule set is downloaded.
- **Import from folder** accepted incomplete copies, and every genome then failed. A copy is now checked first, and refused with the name of the missing part. It keeps the date the data was downloaded, and it never replaces a database you already have, except a protein database that lacks its point-mutation references.
- A damaged species file silently switched species naming to the less precise MLST scheme (*Enterobacter hormaechei* could be reported as *E. cloacae*). The other species file is now still used, and every report says that one could not be read and how to repair it.
- **Shortest contig searched** was ignored by organism typing, so one report could leave out a gene and call it present. All steps now use the same contigs, and the report says how many were left out.
- Two HYDRA-Win windows opened together at the first start could leave CARD cut short but listed as installed. The second one now waits for the first.
- After one failed download, **Retry** did not contact the server again until the app was restarted. Downloads also survive a short outage, a file cut short is no longer taken as complete, and the reason for a failure is shown in full.
- **Remove selected** no longer selects other genomes, quitting stops the search and cleans up, and one unreadable file no longer hides the rest of a folder.

**Known issues in the Windows application, still to be fixed**

- With search cut-offs below the automatic ones (a preset such as *abricate 80% / 80%*, or your own), plasmid replicons found below 95% identity or 60% coverage are not counted, so the Summary can say none. They are listed on the genome's `Plasmids` and `All_hits` sheets with the reason. Automatic settings are not affected.
- When one run mixes meningococcus with group B streptococcus or *H. influenzae*, `Cumulative_results.xlsx` shows some meningococcal typing under the other organism's column. Each genome's own workbook is right.
- On a drive without Windows short names (many USB sticks and some data drives), a space in a genome's file name or folder makes *S. aureus*, *H. influenzae* and *N. meningitidis* typing fail. Use names without spaces there.
- If you set cut-offs for a single database or lower the counted-gene identity, the workbook's `Thresholds` row does not show it. The row `Cut-offs of single databases` is right, and results are not affected.
- On the `Pivot` sheet, the best identity and the coverage beside it can come from two different calls. In `Cumulative_results.xlsx`, `Typing_matrix` can show a note in place of the second genome's name, the resistance in a `Mutations_matrix` header is the first genome's, and stress, virulence and plasmid genes below the cut-offs are left out without saying so. `All_hits` in each genome's own workbook lists every hit.

**Upgrading:** close the old version before you start this one.

**On first launch** HYDRA-Win downloads the four databases it may not ship: CARD, the Ridom *spa* database, hicap's capsule database and ShigEiFinder. Everything else works with no network. If a PC cannot reach them, copy them from another PC (**Databases… → Import from folder…**).

**Databases and licences:** [what the zip carries, from where and under which terms](https://github.com/iowa69/hydra/blob/v1.5.0beta/docs/databases.md), and `db/DATABASES.txt` inside the zip.
