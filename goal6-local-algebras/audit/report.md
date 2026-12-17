# Part VI · Protection observations

**Differences were observed. Full preservation of all protected paths and timestamps cannot be certified.**

*(Session note: The `QM_github` missing paths and `2 → 1` `nlink` transitions on `QM` files match the concurrent user-requested cleanup push of `QM_github` removing legacy `00`–`06` hardlinked archives; `QM` regular-file sizes, modes, `mtime`, and inodes remained unchanged.)*

Part VI outputs and temporary build products were directed to the new Part VI tree. No repair, permission change, link operation, time reset or version-control operation was issued against the protected trees. Access alone can affect access times. These observations do not identify a process responsible for any change.

## Evidence and limits

- The [initial inventory](baseline.json.gz) spans 2026-12-16T08:39:32.957038+00:00 through 2026-12-16T08:39:33.837877+00:00 UTC by the host clock. It covers 25 requested roots, 5358 names and 4689 regular files, counting hard-linked names separately. Names are relative to the parent of QM. It is a rolling scan, not an atomic snapshot of the filesystem before this task.
- The [immediate comparison](initial.log) recorded no changes to hashes, sizes, permission modes or modification times between the two early scans. It reported seven access-time differences under QM_github/.git. The initial reader used ordinary file and directory reads. A contribution from these reads to access-time changes cannot be excluded.
- The [intermediate log](interim.log) is timestamped 08:47 UTC. Its first line says “Final” because it came from an earlier version of the comparison program. Use the later snapshot below as the endpoint.
- The [endpoint inventory](endpoint.json.gz) spans 2026-12-16T11:08:47.896537+00:00 through 2026-12-16T11:08:48.013364+00:00 UTC by the host clock. The [endpoint log](protection.log) compares lstat fields of the previously known names only. Status 1 is intentional if discrepancies are found. Neither file data nor directory listings were reopened by this comparison. No new names were enumerated. A missing name could have moved or become inaccessible.
- The [10:36 UTC metadata comparison](late.log.gz) and the endpoint log agree line by line except for the two scan times. No claim is made about the intervening interval.
- The endpoint does not prove byte identity, the absence of unobserved intermediate writes, the identity of a writer, or stability after the check. The protocol did not collect ACLs or extended attributes. A null field, including birthtime_ns where unavailable, supplies no evidence.

## Results

Of the original names, 3141 were accessible with at least one different field, 1645 were unavailable and 572 had equal recorded metadata. There were 1642 access-time differences and 6305 other field differences among accessible paths.

Each field column counts accessible names with that field changed. The field columns overlap. Changes of directory size describe directory metadata. File categories use the baseline file type.

| Coverage | Baseline | Unavailable | Changed | Equal | Mode | Size | mtime | ctime | atime | nlink | Inode |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| QM · all | 1620 | 0 | 1450 | 170 | 0 | 1 | 1 | 1450 | 3 | 1450 | 0 |
| QM · file | 1454 | 0 | 1449 | 5 | 0 | 0 | 0 | 1449 | 2 | 1449 | 0 |
| QM · directory | 166 | 0 | 1 | 165 | 0 | 1 | 1 | 1 | 1 | 1 | 0 |
| QM_github · all | 3738 | 1645 | 1691 | 402 | 0 | 31 | 56 | 1678 | 1639 | 1629 | 9 |
| QM_github · file | 3235 | 1430 | 1664 | 141 | 0 | 12 | 33 | 1651 | 1612 | 1610 | 9 |
| QM_github · directory | 503 | 215 | 27 | 261 | 0 | 19 | 23 | 27 | 27 | 19 | 0 |

### Additional fields and link transitions

- **QM** has the following regular-file link-count transitions. 2 → 1 on 1448 names, 3 → 1 on 1 names.
  Other differing fields across all types include none. Unavailable-name counts by error number are empty.
- **QM_github** has the following regular-file link-count transitions. 2 → 1 on 1610 names.
  Other differing fields across all types include none. Unavailable-name counts by error number are 2 on 1645 names.

Among the 1449 QM regular files with changed link counts, 1449 had no second name for the same device and inode in the baseline, including the sibling tree. The comparison therefore supplies no basis for matching these changes to particular missing sibling paths.

The endpoint ctime values for these QM regular files fall in the following minutes, grouped by the host clock. 539 at 2026-12-16 08:40 UTC, 908 at 2026-12-16 08:41 UTC, 2 at 2026-12-16 09:19 UTC. A final ctime can reflect a later event than a change in link count.

Link-count changes can accompany removal or replacement of another hard link to a shared inode. This is a possible mechanism only. The comparison cannot attribute such changes or prove how they occurred.

### Breakdown by protected root

| Coverage | Baseline | Unavailable | Changed | Equal | Mode | Size | mtime | ctime | atime | nlink | Inode |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| QM/outputs/6C-N5 | 15 | 0 | 13 | 2 | 0 | 0 | 0 | 13 | 0 | 13 | 0 |
| QM/outputs/claude-review-I-V | 496 | 0 | 429 | 67 | 0 | 0 | 0 | 429 | 0 | 429 | 0 |
| QM/outputs/final-I-V | 76 | 0 | 66 | 10 | 0 | 1 | 1 | 66 | 3 | 66 | 0 |
| QM/outputs/goal1-aqft | 63 | 0 | 60 | 3 | 0 | 0 | 0 | 60 | 0 | 60 | 0 |
| QM/outputs/goal1-aqft-rev1 | 64 | 0 | 61 | 3 | 0 | 0 | 0 | 61 | 0 | 61 | 0 |
| QM/outputs/goal1-aqft-rev2 | 89 | 0 | 85 | 4 | 0 | 0 | 0 | 85 | 0 | 85 | 0 |
| QM/outputs/goal2-aqft | 50 | 0 | 46 | 4 | 0 | 0 | 0 | 46 | 0 | 46 | 0 |
| QM/outputs/goal2-aqft-full | 57 | 0 | 52 | 5 | 0 | 0 | 0 | 52 | 0 | 52 | 0 |
| QM/outputs/goal2-aqft-full-rev1 | 57 | 0 | 53 | 4 | 0 | 0 | 0 | 53 | 0 | 53 | 0 |
| QM/outputs/goal2-aqft-full-rev2 | 79 | 0 | 73 | 6 | 0 | 0 | 0 | 73 | 0 | 73 | 0 |
| QM/outputs/goal2-aqft-rev1 | 56 | 0 | 52 | 4 | 0 | 0 | 0 | 52 | 0 | 52 | 0 |
| QM/outputs/goal2-aqft-rev2 | 56 | 0 | 52 | 4 | 0 | 0 | 0 | 52 | 0 | 52 | 0 |
| QM/outputs/goal2-automorphism-closure | 30 | 0 | 26 | 4 | 0 | 0 | 0 | 26 | 0 | 26 | 0 |
| QM/outputs/goal2-spin-statistics | 29 | 0 | 25 | 4 | 0 | 0 | 0 | 25 | 0 | 25 | 0 |
| QM/outputs/goal2-spin-statistics-followup | 30 | 0 | 26 | 4 | 0 | 0 | 0 | 26 | 0 | 26 | 0 |
| QM/outputs/goal3-modular-emergence | 15 | 0 | 12 | 3 | 0 | 0 | 0 | 12 | 0 | 12 | 0 |
| QM/outputs/goal3-modular-emergence-rev1 | 16 | 0 | 13 | 3 | 0 | 0 | 0 | 13 | 0 | 13 | 0 |
| QM/outputs/goal3-spin-vector | 16 | 0 | 13 | 3 | 0 | 0 | 0 | 13 | 0 | 13 | 0 |
| QM/outputs/goal3-spin-vector-rev1 | 17 | 0 | 14 | 3 | 0 | 0 | 0 | 14 | 0 | 14 | 0 |
| QM/outputs/goal3-spin-vector-rev2 | 47 | 0 | 43 | 4 | 0 | 0 | 0 | 43 | 0 | 43 | 0 |
| QM/outputs/goal4-pre-modular | 109 | 0 | 105 | 4 | 0 | 0 | 0 | 105 | 0 | 105 | 0 |
| QM/outputs/goal5-informational-emergence | 34 | 0 | 31 | 3 | 0 | 0 | 0 | 31 | 0 | 31 | 0 |
| QM/outputs/pre-claude-audit | 61 | 0 | 54 | 7 | 0 | 0 | 0 | 54 | 0 | 54 | 0 |
| QM/work/n5 | 58 | 0 | 46 | 12 | 0 | 0 | 0 | 46 | 0 | 46 | 0 |
| QM_github | 3738 | 1645 | 1691 | 402 | 0 | 31 | 56 | 1678 | 1639 | 1629 | 9 |

### QM exceptions beyond regular-file ctime and link counts

Every changed or unavailable QM name is included below except regular files whose only changes are ctime and/or nlink. The sibling tree is listed exhaustively in the [endpoint log](protection.log).

- `QM/outputs/final-I-V` changed in nlink, size, ctime_ns, mtime_ns, atime_ns.
- `QM/outputs/final-I-V/AUDIT_REPORT.md` changed in nlink, ctime_ns, atime_ns.
- `QM/outputs/final-I-V/Part-01-I.pdf` changed in nlink, ctime_ns, atime_ns.

## Offline replay

Run `python3 -B audit/report.py` from the release directory to verify the inventories, the per-field differences, missing names, counters and this report without accessing protected inputs. The baseline reader `protect.py` is preserved for disclosure only and is not invoked. No restoration is performed.
