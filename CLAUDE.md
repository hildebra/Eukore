# CLAUDE.md

Notes for Claude Code in this repository.

Eukore is a community reference of eukaryote marker genes: a resource for every user, not a profiler. From NCBI's
eukaryote genomes it takes every BUSCO gene of eukaryota_odb12, Eukore's own marker loci, the rDNA operons and the
organelle genes. Each copy and record is checked and given a confidence tier, and all of it is written as one
versioned package (`Eukore_<YYYY.MM>/`, its files and columns in [docs/FORMAT.md](docs/FORMAT.md)). protal's database
build is its main user. The builder is `eukore_build.py` (stages `fetch`, `process`, `package`, `amend`) with the
package `eukore/`. Development happens in a Windows checkout with tests in WSL ([below](#this-machine-the-laptop-and-its-wsl));
full builds run on the HPC through `tools/eukore.sh`.

## Languages

- **Python** for the builder, its tools, the benchmarks and the tests (`unittest`).
- **Shell** only for thin glue: `tools/eukore.sh` (the SLURM chain), `tools/gtdb_sketches.sh`, the benchmarks'
  job scripts.
- **PHP** (no framework, no database) for the website in `website/`, with plain CSS and JavaScript.
- Do not add another language or a heavy dependency without asking. A tool the build calls goes into
  `envs/eukore.yaml` (tiara has its own, `envs/tiara.yaml`).

## Layout

| Path | What goes there |
|---|---|
| `eukore_build.py` | the builder: options, stages, the package stage's order of steps |
| `eukore/` | the build's modules by step: `genomes.py` (the plan, each genome's run), `loci.py`, `qc.py` (checks across species), `tiers.py`, `rrna.py`, `organelle.py`, `same_species.py`, `dropped.py`, `species_pairs.py`, `species_groups.py`, `prokaryote_screen.py`, `protal_sketch.py`, `package.py` (collect and write), `amend.py`, `release.py`, `versions.py`; shared code in `util.py`, `store.py`, `sources.py` |
| `tests/` | one `test_<topic>.py` per area; stand-in tools and fixtures in `tests/fixtures.py` |
| `data/` | curated inputs tracked with the code: model species, supergroups, markers, primers, the intraspecific panel |
| `tools/` | the HPC chain (`eukore.sh`, settings `eukore.conf.example`), one-off builders of `data/` files, preview and probe scripts |
| `benchmarks/` | **all** benchmarking of the package: `eukore_bench/` (comparisons, the read benchmark, figures, the website's data), its job scripts and tables |
| `docs/` | `FORMAT.md` (every file and column), `methods.md` (how and why), `building.md` (running a build, options), benchmark pages |
| `website/` | the website's PHP pages ([website/README.md](website/README.md)) |
| `envs/` | conda environments |
| `local/` | ignored: the cluster's `eukore.conf`, evaluations and hand-overs, results copied from the cluster |

## Reuse before adding

- Before writing a function, option or test helper, search `eukore/`, `tools/` and `benchmarks/` for one that does
  the job. Extend it or move it where both callers can import it; do not copy it.
- One implementation per job:
  - **Downloads**: `sources.download` and `util.fetch_file` (resumed `.part`, retries, checks). No other
    `urlopen`, curl or retry loop.
  - **Big folders** (genomes, WORK): `util.listed` and `util.exists`, one listing per folder (cluster storage has no
    cheap per-file look-up).
  - **Parallel work**: `util.threaded`, `util.ordered`, `util.process_pool`; progress lines by `util.Progress`.
  - **Compressed output**: `util.bgzf_open` (every `.gz` of the package is BGZF).
  - **Done genomes**: `store.py` (packed done folders) and `package.done_table`.
  - **Test fixtures**: `tests/fixtures.py` (taxdump, assembly tables, genomes, stand-ins for miniprot, hmmsearch,
    vsearch, ...).
- Remove what a change makes dead (code, options, tools, tests, docs) in the same change. The readers of older package
  formats (`package.READABLE`) stay unless the task is to drop them.
- **Kept results are keyed by step versions.** When a change alters what a step keeps for later runs, raise that
  step's MAJOR in `eukore/versions.py`, with a history line saying why. Otherwise reruns keep the stale results.
  `tests/test_versions.py` pins the constants of the results kept before step versions existed.

## Tests: extend first, keep them cheap

- Run the suite in WSL with the `eukore-sm` environment:
  ```bash
  cd tests && ~/micromamba/envs/eukore-sm/bin/python3 -m unittest test_tiers test_dropped   # a few modules
  ~/micromamba/envs/eukore-sm/bin/python3 -m unittest discover -s tests -t tests            # the whole suite (~1 min)
  ```
  The modules are top-level (`-t tests`): `tests.test_x` does not import.
- **Extend an existing test before adding one**: another case, input or assertion in the test that already covers
  the path. Write a new test file only when nothing close exists.
- **Use the smallest input that takes the path**, stand-in tools rather than real ones, one thread unless the test is
  about parallel code. Tests check that the build works; they are not benchmarks.
- While working, run only the tests of the change. Before merging into `main`, run the whole suite (under the lock,
  below). A change to docs alone needs no tests.

## Concise output

What the build, the tools and the job scripts print stays short (user, 2026-12-05, for all projects): a few lines a
step, through `say` in `eukore_build.py` (time-stamped and flushed).

- **Progress**: at most one line every few minutes (`util.Progress`), the end said once. No line a genome or an item,
  no line redrawn in place (`\r`).
- **Outside tools**: their progress turned off, or their output written into a log file whose end is said when they
  fail.
- A flood in a job's log is a bug: fix the code that let it through.

## This machine: the laptop and its WSL

The development machine is a 6-core laptop with WSL Ubuntu (about 23 GB of memory). Several Claude sessions use it at
once.

- **Tests run in WSL**, on the checkout through `/mnt/c/...`. The Bash tool is Git Bash: run `wsl -e` from
  PowerShell, or write a `.sh` into the scratchpad and run that (`wsl -e bash <script>`). In a script, quote
  `"PATH=...:$PATH"`: WSL's PATH holds Windows folders with spaces (`Program Files`).
- **One long job at a time**, across all sessions and subagents: the whole test suite, a trial build, a probe of real
  genomes. Run it under the shared lock, after a look at `uptime` and `free -g`:
  ```bash
  flock ~/.revfix_build.lock bash -c 'cd /mnt/c/Users/hildebra/Documents/locDev/EUKDB && ~/micromamba/envs/eukore-sm/bin/python3 -m unittest discover -s tests -t tests'
  ```
  A network-bound job (downloads) never holds the lock. A job that downloads and then computes holds it only around
  the computing step.
- **Ask before large downloads** here (GTDB's sketches, genomes in bulk, FCS-GX's ~470 GB database). Full builds
  belong on the HPC; local checks run on stand-ins or a few genomes.
- **Line endings are LF** (`.gitattributes`). Do not edit with Windows tools that write CRLF.
- **Edit files with the Edit tool**, not `sed -i`, for anything beyond one token (the global CLAUDE.md says why).
- **Scratch**: a task's WSL folders go into one folder of its own, deleted when the task is done. Ask before deleting
  anything else in the WSL home (trial builds, other sessions' runs).
- The website is previewed with `.claude/launch.json`'s `eukore-website` (PHP in WSL).

## The HPC

- `tools/eukore.sh` runs every build: `fetch`, `build` (the process array, then the final job), `final` (the final job
  alone, on a WORK whose genomes are done), `amend`, `qc` (the helpers of the checks), `bench_downloads`, `benchmark`,
  `bundle`. Its settings are `local/eukore.conf` (from `tools/eukore.conf.example`), copied to the cluster's checkout.
- **WORK is kept between builds**: a rebuild reruns only the steps whose MAJOR changed. A new release sets `VERSION` to
  a new month (and, with a new OUT, `SKETCH_FROM` to the last package), so the last release stays as it is.
- **Memory limits the cluster's jobs** more than cores; its file system is slow on many small files. The temporary
  files go on the node's local disk (`--local_tmp`). A download node may name `SLURM_LOCAL_SCRATCH` without having one:
  a download job goes on without it.
- Counts or checks before a rebuild come from a script run on the cluster against the last package and WORK
  (e.g. `tools/preview_fixes.py`). Give the user the command; the cluster is the user's to run.

## Documentation

Update the docs in the same change as the code:

| File | What it says |
|---|---|
| `README.md` | what Eukore holds, what it leaves out ("Left out"), where to find each thing, the version's status entry |
| `docs/FORMAT.md` | every file and column of the package, the manifest, and a `## Changes` entry per format |
| `docs/methods.md` | how each part is made and why, with the measurements behind a threshold |
| `docs/building.md` | stages, options (a row each, with its default), what a rerun repeats |

- Eukore's docs keep their dates: a part or column added later says "since YYYY-MM-DD" (and its format), so a user
  of an older package knows what it holds.
- Evaluations, audits and hand-overs stay in `local/`, not in the repository, unless the user asks to keep one.

## Versions, commits and cleanup

- **Eukore's version** is `__version__` in `eukore/__init__.py`. A change users see (the package's contents, options,
  a format) bumps it and adds a status entry to the README.
- **The package format** is `package.FORMAT`. New or changed files or columns raise it: add the old one to
  `package.READABLE`, a `## Changes` entry in `docs/FORMAT.md`, and the format in the README. A new column goes last,
  so a reader of the format before needs no change.
- **Commit subjects** name the area and the effect: `Prokaryote screen: ...`, `Species pairs: ...`; a version's commit
  `Eukore x.y.z, format n: ...`. End every message with the attribution line of the system's instructions.
- **Branches**: a small change goes on the branch the checkout is on. A change of several steps, or one beside other
  sessions' work in the checkout (`git status --short` shows tracked files this task did not touch), gets a branch
  `claude/<topic>`. Stage files by name, never `-A` beside other sessions' files, and never `local/` or secrets.
- **Claude commits, merges and pushes without being asked** (user, 2026-12-09), once the work is finished: its tests
  pass and nothing waits on the user's decision. On `main`: `git pull --rebase` if origin moved, then push. On a
  branch: fast-forward `main` to it when `main` has not moved (else rebase the branch onto `main` and run the suite
  again), then push `main`. Say what was committed and pushed. A user's "don't commit yet" holds until they lift it.
- **Cleanup**, once pushed: delete the branch (`git branch -d`, and on origin), its worktree, its WSL scratch and
  scratchpad files. Leave anything unmerged, uncommitted or made by another session, and say so.

## Subagents

- Run subagents on Opus unless the user says otherwise.
- Every brief for a subagent that tests or runs jobs repeats the lock and the own-tests-only rules above, and says
  that the main session runs the whole suite once on the merged result.
