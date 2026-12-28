# Candidate validation on Armis2

These local checks were run on Linux x86-64 on 19–20 December 2026. Read the
[study designs](BENCHMARK_PLAN.md) before reusing any panel. The development
[priorities](DEVELOPMENT_PRIORITIES.md) include the outstanding decisions.

## 0.8.4rc1

**The Linux patch passed the fixed-input check.** Keep the 0.8.3 model, index
format 14 and summary schema 12. The new diagnostics expose limits of the existing
fit. They do not establish convergence. Native Apple Silicon testing and full
preflight on that platform remain open. The 0.8.3 Mac results cannot cover these changes.

### Scientific identity

Compare one thread using the installed 0.8.3 control with eight at `c197c5c6`, with the
same BAM order, index, seed and assignment mode on each side. The table summarizes
file checks within each panel. Inputs overlap across panels.

| Panel | Assignment | Runs per build | Input pairs | Equal file pairs | Loci at iteration limit | Libraries with unstranded capture warning |
|---|---|---:|---:|---:|---:|---:|
| Repeatability | Sampled | 64 | 208,000,000 | 384 / 384 | 353 | 15 |
| Ladder | Fractional | 16 | 160,000,000 | 96 / 96 | 87 | 3 |
| K562 | Fractional | 1 | 80,996,503 | 6 / 6 | 540 | 0 |

Every pair of files matched byte for byte. The 158,054,316 bytes per build span
the transcript, gene, nascent, locus, fragment length and calibration track tables.
Run metadata and the timed locus profile are outside this comparison. The K562
eight-thread run took 2,112 s with a peak of 30,315,516 KiB (28.91 GiB). The runs
used different CPU budgets. Use paired, same-host trials to compare speed.

The subsequent commit `3aa73eb1` changes only `scripts/design/paired_score.py`
and its tests. A BAM metadata change now triggers verification against the original
digest. All 95 unpacked wheel members and the installed `rigel` directories matched
between those two commits. Installer receipts refer to their respective build paths
and archives. The preflight, conda package and full-panel measurements above apply
to `c197c5c6`. The fresh checkout tests below cover `3aa73eb1`.

### Packaging, thread safety and interrupted writes

* GCC and Clang each passed 5,637 tests with warnings treated as errors. The
  Linux x86-64 ABI3 wheel passed 5,627 tests under each of Python 3.12.16,
  3.13.18 and 3.14.11. Ten checkout-only tests skipped per installed run. The
  3.12 environment used NumPy 1.26.4, pandas 2.1.4 and PyArrow 14.0.2. Both
  later interpreters used 2.5.5, 3.1.2 and 26.0.1 respectively.
* The local Python 3.12 conda recipe built and passed its package checks. Full
  preflight passed with rebuilt panel inputs. Preflight checks cache compatibility
  and availability independently of scoring.
* ThreadSanitizer and AddressSanitizer with UndefinedBehaviorSanitizer each passed
  the log-gamma and ordered scanner harnesses. Each scanner pass included eight
  exact trials, 24 interrupted trials and 16 stop trials. These focused checks
  cover the native harnesses only.
* Both tested mounts reported NFSv3. On two hosts, shared readers could coexist,
  conflicting writers failed, and the second host recovered after a writer was
  killed mid-publication. The scratch cache also passed interrupted publication
  and retry. A previous failure involved stale metadata after recovery. Run the
  [two-node probe](../../scripts/README.md#shared-storage-on-slurm) against the
  installed candidate on every target filesystem, including Lustre if used.

### Rechecking this result

Follow [the release checks](../TESTING.md) with a clean native build. Check the
original input digests and solver options, then compare both counts and all six
file hashes. Preserve flags and iteration limits even if the tables match.
A change in BAM order is a separate experiment for the development line.

Check the per-library manifests separately when reproducing the
scientific comparison.
