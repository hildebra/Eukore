#!/bin/bash
# Eukore's build on a SLURM cluster: the download as one job, everything after it as one chain (since 2026-11-10).
#
#   bash tools/eukore.sh fetch        # the download job, on the node with internet
#   bash tools/eukore.sh build [N]    # N process jobs (an array; default TASKS), then the final job after them
#   AFTER=<job id> bash tools/eukore.sh build   # the chain begun only once that job (the fetch) has ended well
#   REVERSION=1 bash tools/eukore.sh build      # once, on a build whose genomes an older Eukore ran: --reversion
#   bash tools/eukore.sh final        # the final job alone, no array: the genomes done, the package made again
#                                     # (build and final: with FINAL_OPTS' --protal, a download job before the final
#                                     # job fetches the genomes protal's sketch takes that the last prune deleted)
#   bash tools/eukore.sh amend        # a finished package given format 8's files in place (since 2026-11-28): the pruned
#                                     # genomes fetched again, then protal's sketch, the prokaryote screen, the species pairs
#   bash tools/eukore.sh qc [N]      # N helpers of the package stage's vsearch checks (the final job submits them)
#   bash tools/eukore.sh sketch      # protal's sketch of the final job's request, a job of its own (the final job
#                                     # submits it with FINAL_OPTS' --protal; since 2026-12-09)
#   bash tools/eukore.sh bench_downloads  # benchmarks/' downloads into BENCH (a download node; AFTER=<final job>)
#   bash tools/eukore.sh benchmark   # benchmarks/ on the finished package: the comparisons, the read benchmark and
#   AFTER=<bench_downloads job> bash tools/eukore.sh benchmark   # the figures (a compute node), after the downloads
#   bash tools/eukore.sh bundle      # the benchmark run in one tar.gz (OUT/Eukore_<V>_benchmarks_evaluation.tar.gz: `benchmark` makes it too)
#
# The comparisons with other references, the read benchmark and the figures are not the build's (since
# 2026-11-12; until then the `compare` step and the final job's --read_compare): benchmarks/README.md runs them on
# the finished package, `bench_downloads` and `benchmark` here (since 2026-11-17; two jobs, each on its own
# partition) with the settings' folders: the other references'
# downloads and their comparable forms in BENCH (kept between builds), the results in BENCH_RESULTS. Since 2026-11-19
# `build` and `final` link both jobs after the final job themselves where BENCH is set (BENCH_AFTER_FINAL=0: not).
#
# `build` submits both jobs at once. The process jobs share the genomes out by their claims; each, once no genome
# is left for it, goes on with the steps that take one done genome at a time under its claim (the backfill with its
# clade hold-outs, the assembly metadata, the packing of older done folders, since 2026-11-11 the organelle genes
# and the gene models' comparison), and stops
# (--stage process --genomes_only). The final job starts once every one of them has ended, however it ended
# (afterany: a task that timed out or crashed does not leave the chain pending for good), runs the genomes and
# steps they left, waits for any still claimed, makes the passes over all genomes and writes the package
# (--stage process,package, one run and one plan). Every job is resumable: `build` again goes on where the last
# chain stopped.
#
# Settings (the folders, the partitions, the build's options): tools/eukore.conf.example, copied to
# local/eukore.conf of this checkout, or to the file $EUKORE_CONF names.
#SBATCH -N 1
#SBATCH --export=ALL
set -Eeuo pipefail
trap 'rc=$?; echo "line $LINENO: \"$BASH_COMMAND\" exited $rc" >&2' ERR

STEP=${1:?give fetch, build, final, amend, qc, sketch, bench_downloads, benchmark or bundle}
# sbatch runs a copy of this script from its spool folder: a job gets the script's own path from the submitting call
if [[ -n ${SLURM_JOB_ID:-} && -n ${EUKORE_SH:-} ]]; then SELF=$EUKORE_SH; else SELF=$(readlink -f "$0"); fi
CONF=${EUKORE_CONF:-$(dirname "$(dirname "$SELF")")/local/eukore.conf}
if [[ ! -f $CONF ]]; then
    echo "no settings at $CONF: copy tools/eukore.conf.example there, or name the file with EUKORE_CONF" >&2
    exit 1
fi
TASKS=8; QC_TASKS=0; QC_IDLE=1800; MAMBA_ENV=eukore; GEN=; SOURCES=; SCR=; LOGS=; SKETCH_FROM=; SKETCH_APART=1
BUILD_OPTS=(); FETCH_OPTS=(); FINAL_OPTS=(); AMEND_OPTS=(); SBATCH_ALL=(); SBATCH_FETCH=(); SBATCH_PROCESS=(); SBATCH_FINAL=(); SBATCH_QC=()
SBATCH_SKETCH=()
BENCH=; BENCH_RESULTS=; BENCH_DOWNLOADS_OPTS=(); BENCH_OPTS=(); FIGURE_OPTS=(); SBATCH_BENCH_DOWNLOADS=()
SBATCH_BENCH=(); BENCH_AFTER_FINAL=1; BENCH_JOBS=
source "$CONF"
: "${PDIR:?$CONF: PDIR}" "${WORK:?$CONF: WORK}" "${OUT:?$CONF: OUT}" "${VERSION:?$CONF: VERSION}"
PACKAGE=$OUT/Eukore_$VERSION
BENCH_RESULTS=${BENCH_RESULTS:-$OUT/Eukore_${VERSION}_benchmarks}
# each benchmarks' job on its own partition: the downloads where the fetch runs, the benchmarks where the processes do
(( ${#SBATCH_BENCH_DOWNLOADS[@]} )) || SBATCH_BENCH_DOWNLOADS=(${SBATCH_FETCH[@]+"${SBATCH_FETCH[@]}"})
(( ${#SBATCH_BENCH[@]} )) || SBATCH_BENCH=(${SBATCH_PROCESS[@]+"${SBATCH_PROCESS[@]}"})
# protal's sketch job (since 2026-12-09) on the final job's kind of node: the sketch takes its memory
(( ${#SBATCH_SKETCH[@]} )) || SBATCH_SKETCH=(${SBATCH_FINAL[@]+"${SBATCH_FINAL[@]}"})

submit() {  # submit NAME [sbatch's options] -- STEP: the job's ID; fails when sbatch refuses the job
    local name=$1 opts=() call jid
    shift
    while [[ $1 != -- ]]; do opts+=("$1"); shift; done
    # the logs named by the job's step (since 2026-11-16; until then eukore.<job>.*txt for every step): fetch.<job>,
    # final.<job>, and an array's process.<array>_<task>, qc.<array>_<task>
    local step=${name#Eukore-} id=%j
    step=${step,,}
    [[ " ${opts[*]} " != *" --array="* ]] || id=%A_%a
    [[ -z $LOGS ]] || opts+=(-o "$LOGS/$step.$id.otxt" -e "$LOGS/$step.$id.etxt")
    call=(sbatch --parsable -J "$name" ${SBATCH_ALL[@]+"${SBATCH_ALL[@]}"} "${opts[@]}" "$SELF" "$2")
    # checked here: submit runs inside $(...), where bash drops set -e (until 2026-11-10 a refused job gave an empty
    # ID, and `build` went on to a final job with a dependency on no job)
    if ! jid=$(EUKORE_SH=$SELF EUKORE_CONF=$CONF "${call[@]}") || [[ -z $jid ]]; then
        {
            echo "sbatch refused $name, submitted as:"
            printf ' %q' "${call[@]}"
            echo
            # 2026-11-10 on the EI cluster: not the job count, as first thought; the list qib-medium,ei-medium,
            # ei-largemem refused even a single job, since ei-largemem alone refused it
            printf '%s\n' "SLURM gives this one message for limits on the number of jobs, their size and their time;" \
                "with several partitions (-p a,b,c), one partition that refuses refuses the whole job. The same" \
                "call with --test-only, each partition alone, then one option changed at a time, finds which." \
                "The limits: sacctmgr show qos format=name%20,mintres%30,maxwall,maxsubmitpu,maxjobspu,maxtrespu%30"
        } >&2
        exit 1  # leaves the $(...) only: the caller decides
    fi
    echo "${jid%%;*}"
}

run_stage() {  # run_stage STAGE [the stage's options]: Eukore's build with the settings' folders, inside a job
    local stage=$1 cmd tiara
    shift
    echo "SLURM job ${SLURM_JOB_ID:--} (array ${SLURM_ARRAY_JOB_ID:--} task ${SLURM_ARRAY_TASK_ID:--}) on" \
        "$HOSTNAME: --stage $stage"
    activate
    cmd=(python3 "$PDIR/eukore_build.py" --build_dir "$WORK" --out "$OUT" --version "$VERSION" --stage "$stage")
    [[ -z $GEN ]] || cmd+=(--genomes "$GEN")
    [[ -z $SOURCES ]] || cmd+=(--sources "$SOURCES")
    [[ -z ${REVERSION:-} ]] || cmd+=(--reversion)
    tiara=$(tiara_of)
    [[ -z $tiara ]] || cmd+=(--tiara "$tiara")
    "${cmd[@]}" ${BUILD_OPTS[@]+"${BUILD_OPTS[@]}"} -t "${SLURM_CPUS_PER_TASK:-2}" "$@"
}

tiara_of() {  # tiara's own environment's program (it needs a Python of 3.9 or older: envs/tiara.yaml), or nothing
    # since 2026-11-14: the 2026-11 build ran without tiara ("no tiara: windows not classified"), as the eukore
    # environment holds none. TIARA_ENV in the settings names its environment (default eukore-tiara, envs/tiara.yaml's
    # name), found under micromamba's root; TIARA a program itself
    local env=${TIARA_ENV:-eukore-tiara} root=${MAMBA_ROOT_PREFIX:-$HOME/micromamba}
    if [[ -n ${TIARA:-} ]]; then
        echo "$TIARA"
    elif [[ -x $root/envs/$env/bin/tiara ]]; then
        echo "$root/envs/$env/bin/tiara"
    elif [[ -n ${TIARA_ENV:-} ]] && command -v micromamba > /dev/null \
            && micromamba env list 2> /dev/null | awk -v e="$env" '$1 == e {print $NF}' | grep -q .; then
        echo "$(micromamba env list | awk -v e="$env" '$1 == e {print $NF}')/bin/tiara"
    fi
}

activate() {  # the settings' micromamba environment, inside a job
    set +eu  # an environment's activation scripts are not written for these
    eval "$(micromamba shell hook -s bash)"
    [[ ${CONDA_DEFAULT_ENV:-} == "$MAMBA_ENV" ]] || micromamba activate "$MAMBA_ENV"
    set -eu
}

need_bench() {  # the settings' BENCH: the benchmarks' steps need it
    if [[ -z $BENCH ]]; then
        echo "$CONF: BENCH, the benchmarks' folder (the other references, kept between builds), is not set" >&2
        exit 1
    fi
}

bench_chain() {  # the benchmark jobs after a final job (since 2026-11-19): `build` and `final` link them themselves
    # bench_downloads once the final job ended well (afterok: the package written), benchmark after it however it
    # ended (afterany: a download that failed leaves that reference out) and only after a final job that ended well
    # (an old package at the same path is not measured). Without BENCH, or with BENCH_AFTER_FINAL=0, it says how to
    # start them by hand.
    local final=$1 downloads benchmark
    local by_hand="bash $SELF bench_downloads (AFTER=$final to wait for the final job), then AFTER=<its job id> bash $SELF benchmark"
    if [[ -z $BENCH ]]; then
        echo "benchmarks: not linked (BENCH of $CONF is not set). After the final job: $by_hand"
        return 0
    fi
    if [[ $BENCH_AFTER_FINAL == 0 ]]; then
        echo "benchmarks: not linked (BENCH_AFTER_FINAL=0). After the final job: $by_hand"
        return 0
    fi
    if ! downloads=$(submit Eukore-bench_downloads ${SBATCH_BENCH_DOWNLOADS[@]+"${SBATCH_BENCH_DOWNLOADS[@]}"} \
        --dependency="afterok:$final" --kill-on-invalid-dep=yes -- _bench_downloads); then
        echo "benchmarks: not linked (their downloads job refused). After the final job: $by_hand" >&2
        return 0
    fi
    if ! benchmark=$(submit Eukore-benchmark ${SBATCH_BENCH[@]+"${SBATCH_BENCH[@]}"} \
        --dependency="afterany:$downloads,afterok:$final" --kill-on-invalid-dep=yes -- _benchmark); then
        scancel "$downloads"
        echo "benchmarks: not linked (their job refused; downloads job $downloads cancelled). After the final job:" \
            "$by_hand" >&2
        return 0
    fi
    BENCH_JOBS="$benchmark $downloads"
    echo "benchmarks after it: downloads job $downloads (once the package is written), benchmark job $benchmark" \
        "(the tables and figures into $BENCH_RESULTS, the website's page, the bundle" \
        "$OUT/$(basename "$BENCH_RESULTS")_evaluation.tar.gz)"
}

wants_sketch() {  # FINAL_OPTS give --protal: the final job makes protal's genome sketch
    local o
    for o in ${FINAL_OPTS[@]+"${FINAL_OPTS[@]}"}; do
        [[ $o != --protal && $o != --protal=* ]] || return 0
    done
    return 1
}

sketch_package() {  # SKETCH_PACKAGE: the finished package whose representatives protal's sketch takes the genomes of
    # (the settings' SKETCH_FROM, else PACKAGE where it is finished, else the newest finished OUT/Eukore_*), empty where
    # there is none
    local m name
    SKETCH_PACKAGE=
    if [[ -n ${SKETCH_FROM:-} && $SKETCH_FROM != none ]]; then
        SKETCH_PACKAGE=${SKETCH_FROM%/}
        return 0
    fi
    if [[ -f $PACKAGE/manifest.json ]]; then
        SKETCH_PACKAGE=$PACKAGE
        return 0
    fi
    for m in "$OUT"/Eukore_*/manifest.json; do  # a pattern that matches nothing stays as it is: not a file
        name=${m%/manifest.json}
        name=${name##*/}
        [[ $name != Eukore_*_* ]] || continue  # Eukore_<version>_benchmarks and the like: no package
        if [[ -f $m && ( -z $SKETCH_PACKAGE || $m -nt $SKETCH_PACKAGE/manifest.json ) ]]; then
            SKETCH_PACKAGE=${m%/manifest.json}
        fi
    done
}

sketch_genomes_job() {  # sketch_genomes_job DEPENDENCY -> SKETCH_JOB (since 2026-11-28): before a final job whose
    # FINAL_OPTS give --protal, a job on a node with internet fetching the genomes the last build's prune deleted that
    # protal's sketch takes (the newest finished package's representatives, sketch_package; GTDB's sketches too, the
    # copies' prokaryote screen's): the final job sketches only the genomes on disk, and prunes them again after.
    # Empty where none is needed (no --protal; no finished package: a first build's genomes are all on disk). A job
    # sbatch refuses ends the script before any other is submitted.
    # SKETCH_FROM of the settings names that package where it is not in OUT (a rebuild into a new OUT), `none`: no
    # fetch (only the genomes on disk sketched)
    local dep=$1
    SKETCH_JOB=
    wants_sketch || return 0
    if [[ ${SKETCH_FROM:-} == none ]]; then
        echo "protal sketch: SKETCH_FROM=none, no pruned genomes fetched again (only the genomes on disk sketched)"
        return 0
    fi
    sketch_package
    if [[ -n ${SKETCH_FROM:-} && ! -f $SKETCH_PACKAGE/manifest.json ]]; then
        echo "no job submitted: SKETCH_FROM of $CONF, $SKETCH_FROM, is no finished package (no manifest.json)" >&2
        exit 1
    fi
    if [[ -z $SKETCH_PACKAGE ]]; then
        # a WORK with done genomes was built before, its genomes likely pruned: say so rather than sketch a part
        # (2026-11-28: a rebuild into a new OUT found no package there)
        if [[ -n $(find "$WORK/done" -mindepth 1 -maxdepth 1 -print -quit 2> /dev/null) ]]; then
            {
                echo "no job submitted: FINAL_OPTS give --protal and $WORK holds done genomes, but $OUT holds no"
                echo "finished package whose representatives' pruned genomes to fetch again for the sketch. Set"
                echo "SKETCH_FROM in $CONF to the last build's package (e.g. SKETCH_FROM=<its OUT>/Eukore_<version>),"
                echo "or SKETCH_FROM=none to sketch only the genomes on disk."
            } >&2
            exit 1
        fi
        echo "protal sketch: no finished package in $OUT and no done genome, so no pruned genomes to fetch again"
        return 0
    fi
    export EUKORE_SKETCH_FROM=$SKETCH_PACKAGE  # the job's package: sbatch passes the environment (--export=ALL)
    if ! SKETCH_JOB=$(submit Eukore-sketch_genomes ${SBATCH_FETCH[@]+"${SBATCH_FETCH[@]}"} \
        ${dep:+--dependency=$dep --kill-on-invalid-dep=yes} -- _sketch_genomes); then
        echo "no job submitted: the sketch's genome fetch refused (FINAL_OPTS give --protal)" >&2
        exit 1
    fi
    echo "protal sketch: job $SKETCH_JOB fetches the genomes of $SKETCH_PACKAGE's representatives the prune deleted" \
        "(and GTDB's sketches); the final job waits for it"
}

newest_log() {  # NEWEST_LOG: the most recently written LOGS/NAME.<job>.otxt, or empty where there is none
    local f
    NEWEST_LOG=
    for f in "$LOGS/$1".*.otxt; do  # a pattern that matches nothing stays as it is: not a file
        if [[ -f $f && ( -z $NEWEST_LOG || $f -nt $NEWEST_LOG ) ]]; then NEWEST_LOG=$f; fi
    done
}

bench_bundle() {  # the benchmark run's evaluation bundle (since 2026-11-18): OUT/Eukore_<version>_benchmarks_evaluation.tar.gz
    # the results' tables and figures, what attracts the background reads, the newest benchmark job's logs (the running
    # job's own, or, for the step `bundle` alone, the run's that made the results) and the newest bench_downloads job's:
    # a file to copy into local/ of the checkout to have the run looked at. Never fails the job.
    local logs=() name
    if [[ -n $LOGS ]]; then
        for name in benchmark bench_downloads; do
            newest_log "$name"
            [[ -z $NEWEST_LOG ]] || logs+=("$NEWEST_LOG" "${NEWEST_LOG%.otxt}.etxt")
        done
    fi
    local IFS=:
    PYTHONPATH=$PDIR/benchmarks${PYTHONPATH:+:$PYTHONPATH} python3 -m eukore_bench.bundle "$PACKAGE" "$BENCH_RESULTS" \
        --bench "$BENCH" --logs "${logs[*]-}" || echo "no benchmark bundle (eukore_bench.bundle failed)" >&2
}

need_local_tmp() {  # the node's local disk: the process and the final job need it (the shared file system's I/O)
    if [[ -z $SCR ]]; then
        echo "no local temporary folder on $HOSTNAME (SCR of $CONF is empty: SLURM_LOCAL_SCRATCH not set?)" >&2
        exit 1
    fi
}

case $STEP in
fetch)
    [[ -z $LOGS ]] || mkdir -p "$LOGS"
    jid=$(submit Eukore-fetch ${SBATCH_FETCH[@]+"${SBATCH_FETCH[@]}"} -- _fetch)
    echo "fetch: job $jid. The chain after it: AFTER=$jid bash $SELF build"
    ;;
build)
    tasks=${2:-$TASKS}
    # no chain on sources the fetch stage never filled, unless it waits for a fetch job (2026-11-11: on a new WORK,
    # every task of the array crashed in seconds, NCBI's taxonomy missing, and the final job would have too)
    if [[ -z ${AFTER:-} && ! -s ${SOURCES:-$WORK/sources}/taxdump.tar.gz ]]; then
        echo "no sources in ${SOURCES:-$WORK/sources} (its taxdump.tar.gz missing): the fetch stage first, the chain" \
            "after it: bash $SELF fetch, then AFTER=<its job id> bash $SELF build" >&2
        exit 1
    fi
    [[ -z $LOGS ]] || mkdir -p "$LOGS"
    # a fetch job that failed cancels the chain (both jobs wait for it), rather than leaving it pending
    after=${AFTER:+afterok:$AFTER}
    sketch_genomes_job "$after"  # with --protal, beside the array: the sketch's pruned genomes (since 2026-11-28)
    if ! process=$(submit Eukore-process ${SBATCH_PROCESS[@]+"${SBATCH_PROCESS[@]}"} --array=1-"$tasks" \
        ${after:+--dependency=$after --kill-on-invalid-dep=yes} -- _process); then
        [[ -z $SKETCH_JOB ]] || { scancel "$SKETCH_JOB"; echo "job $SKETCH_JOB cancelled: no array after it" >&2; }
        exit 1
    fi
    # the chain whole or not at all: an array without its final job would never be packaged
    if ! final=$(submit Eukore-final ${SBATCH_FINAL[@]+"${SBATCH_FINAL[@]}"} \
        --dependency="afterany:$process${SKETCH_JOB:+:$SKETCH_JOB}${after:+,$after}" --kill-on-invalid-dep=yes \
        -- _final); then
        scancel "$process" ${SKETCH_JOB:+"$SKETCH_JOB"}
        echo "array job $process${SKETCH_JOB:+ and job $SKETCH_JOB} cancelled: no final job after it" >&2
        exit 1
    fi
    echo "process: array job $process, $tasks tasks; final (the genomes left, the passes, the package): job $final"
    bench_chain "$final"  # the benchmarks after the final job (since 2026-11-19)
    echo "to stop the chain: scancel ${BENCH_JOBS:+$BENCH_JOBS }$final $process${SKETCH_JOB:+ $SKETCH_JOB} (the later" \
        "jobs first: each starts when the one before it ends)"
    ;;
final)  # the final job alone (since 2026-11-12): its genomes all done, a package stage to run again (no array)
    [[ -z $LOGS ]] || mkdir -p "$LOGS"
    after=${AFTER:+afterany:$AFTER}
    sketch_genomes_job "$after"  # with --protal, first: the sketch's pruned genomes (since 2026-11-28)
    if [[ -n $SKETCH_JOB ]]; then after=afterany:$SKETCH_JOB${AFTER:+:$AFTER}; fi
    if ! final=$(submit Eukore-final ${SBATCH_FINAL[@]+"${SBATCH_FINAL[@]}"} \
        ${after:+--dependency=$after --kill-on-invalid-dep=yes} -- _final); then
        [[ -z $SKETCH_JOB ]] || { scancel "$SKETCH_JOB"; echo "job $SKETCH_JOB cancelled: no final job after it" >&2; }
        exit 1
    fi
    echo "final (the genomes left, the passes, the package): job $final"
    bench_chain "$final"  # the benchmarks after it (since 2026-11-19)
    if [[ -n $BENCH_JOBS || -n $SKETCH_JOB ]]; then
        echo "to stop the chain: scancel ${BENCH_JOBS:+$BENCH_JOBS }$final${SKETCH_JOB:+ $SKETCH_JOB}"
    fi
    ;;
_fetch)  # unfinished downloads on the node's local disk where it has one, else beside the genomes
    run_stage fetch ${SCR:+--local_tmp "$SCR"} ${FETCH_OPTS[@]+"${FETCH_OPTS[@]}"}
    ;;
_process)
    need_local_tmp
    run_stage process --genomes_only --local_tmp "$SCR"
    ;;
_final)
    need_local_tmp
    # the vsearch checks across species shared with QC_TASKS helper jobs, which the package stage submits itself once
    # their inputs are written (since 2026-11-11); since 2026-11-19 the process stage's passes over the genomes too
    # (the organelle genes of the assemblies, the gene models' comparison), which submit them first
    helpers=()
    if (( ${QC_TASKS:-0} > 0 )); then helpers=(--qc_helpers "bash $(printf %q "$SELF") qc" --qc_tasks "$QC_TASKS"); fi
    # with --protal, protal's sketch and its contig screen made by a job of their own (`sketch`, SBATCH_SKETCH), which
    # the package stage submits once the BUSCO checks are done (since 2026-12-09; SKETCH_APART=0: in this job, last)
    if wants_sketch && [[ ${SKETCH_APART:-1} != 0 ]]; then helpers+=(--protal_job "bash $(printf %q "$SELF") sketch"); fi
    # this job's own logs, in the evaluation bundle the package stage writes (OUT/Eukore_<version>_evaluation.tar.gz)
    [[ -z $LOGS ]] || export EUKORE_LOGS="$LOGS/final.$SLURM_JOB_ID.otxt:$LOGS/final.$SLURM_JOB_ID.etxt"
    run_stage process,package --local_tmp "$SCR" ${helpers[@]+"${helpers[@]}"} \
        ${FINAL_OPTS[@]+"${FINAL_OPTS[@]}"}
    ;;
qc)  # the helpers of the package stage's searches (the loci's vsearch, since 2026-11-13 the rRNA checks', the SSU
    # models' cmsearch and the 18S cmalign parts too) and, since 2026-11-19, of the final job's passes over the
    # genomes (WORK/qc/*/pass.pkl): QC_TASKS (or N) jobs, each searching loci till none is left
    tasks=${2:-$QC_TASKS}
    if (( tasks < 1 )); then
        echo "no helpers: QC_TASKS of $CONF is 0, and no number given (bash $SELF qc N)" >&2
        exit 1
    fi
    [[ -z $LOGS ]] || mkdir -p "$LOGS"
    jid=$(submit Eukore-qc ${SBATCH_QC[@]+"${SBATCH_QC[@]}"} --array=1-"$tasks" -- _qc)
    echo "qc: array job $jid, $tasks helpers searching the loci of $WORK/qc" >&2
    echo "$jid"  # the last line: the package stage cancels the helpers when it ends
    ;;
_qc)
    activate
    echo "SLURM job ${SLURM_JOB_ID:--} (array ${SLURM_ARRAY_JOB_ID:--} task ${SLURM_ARRAY_TASK_ID:--}) on $HOSTNAME: qc"
    cd "$PDIR"
    # the searches' temporary files on this node's local disk (SCR), where it has one (since 2026-11-17)
    if [[ -n $SCR ]] && mkdir -p "$SCR/qc"; then export TMPDIR=$SCR/qc; fi
    # waits QC_IDLE seconds for the final job's next search once none is left (since 2026-11-15: one helper array
    # serves the final job's every search), till the final job ends (WORK/qc/helpers.stop)
    python3 -m eukore.qc helper "$WORK/qc" -t "${SLURM_CPUS_PER_TASK:-2}" --idle "${QC_IDLE:-1800}"
    ;;
sketch)  # protal's sketch and its contig screen of the final job's request (since 2026-12-09): one job, which the
    # final job's package stage submits itself (--protal_job) and waits for before the prune
    [[ -z $LOGS ]] || mkdir -p "$LOGS"
    jid=$(submit Eukore-sketch ${SBATCH_SKETCH[@]+"${SBATCH_SKETCH[@]}"} -- _sketch)
    echo "sketch: job $jid, protal's sketch of $WORK/protal_sketch/job/request.json" >&2
    echo "$jid"  # the last line: the package stage waits for this job
    ;;
_sketch)  # its temporary files on the node's local disk where it has one
    run_stage sketch ${SCR:+--local_tmp "$SCR"}
    ;;
amend)  # a finished package given format 8's files in place (since 2026-11-28; eukore/amend.py): protal's genome
    # sketch (AMEND_OPTS' --protal, default FINAL_OPTS'), the copies' prokaryote screen, the species pairs. Two jobs:
    # amend_fetch on a node with internet (GTDB's sketches; the package's genomes the prune deleted, for the sketch),
    # then amend on a compute node after it, however it ended (a genome not fetched is left out of the sketch)
    if [[ ! -f $PACKAGE/manifest.json ]]; then
        echo "no finished package at $PACKAGE: nothing to amend" >&2
        exit 1
    fi
    # before the fetch of its genomes (TB), not after it (since 2026-12-23)
    if ! grep -qE '^ "format": 7,?$' "$PACKAGE/manifest.json"; then
        echo "$PACKAGE is not of format 7, the only one amended: bash $SELF final writes it again from $WORK" >&2
        exit 1
    fi
    [[ -z $LOGS ]] || mkdir -p "$LOGS"
    fetch=$(submit Eukore-amend_fetch ${SBATCH_FETCH[@]+"${SBATCH_FETCH[@]}"} -- _amend_fetch)
    if ! jid=$(submit Eukore-amend ${SBATCH_FINAL[@]+"${SBATCH_FINAL[@]}"} --dependency="afterany:$fetch" \
        --kill-on-invalid-dep=yes -- _amend); then
        scancel "$fetch"
        echo "amend_fetch job $fetch cancelled: no amend job after it" >&2
        exit 1
    fi
    echo "amend: fetch job $fetch (GTDB's sketches, the sketch's pruned genomes), then job $jid ($PACKAGE amended" \
        "in place, then OUT/release/). To stop it: scancel $jid $fetch"
    ;;
_amend_fetch)
    run_stage amend --amend_fetch ${SCR:+--local_tmp "$SCR"} ${FETCH_OPTS[@]+"${FETCH_OPTS[@]}"}
    ;;
_sketch_genomes)  # (since 2026-11-28) the genomes protal's sketch takes that the prune deleted, before a final job
    from=${EUKORE_SKETCH_FROM:-}
    if [[ -z $from ]]; then
        sketch_package
        from=$SKETCH_PACKAGE
    fi
    if [[ -z $from || ! -f $from/manifest.json ]]; then
        echo "no finished package (${from:-none in $OUT}): no genomes to fetch again for protal's sketch" >&2
        exit 1
    fi
    # --stage amend --amend_fetch of that package, which may be in another OUT (its folder and version after
    # run_stage's: the last one given counts; the genomes into GEN all the same)
    from=${from%/}
    run_stage amend --amend_fetch --out "${from%/*}" --version "${from##*/Eukore_}" ${SCR:+--local_tmp "$SCR"} \
        ${FETCH_OPTS[@]+"${FETCH_OPTS[@]}"}
    ;;
_amend)
    (( ${#AMEND_OPTS[@]} )) || AMEND_OPTS=(${FINAL_OPTS[@]+"${FINAL_OPTS[@]}"})
    run_stage amend ${SCR:+--local_tmp "$SCR"} ${AMEND_OPTS[@]+"${AMEND_OPTS[@]}"}
    ;;
bench_downloads)  # the benchmarks' downloads into BENCH (since 2026-11-17): a job of its own, on a node with internet
    need_bench
    if [[ -z ${AFTER:-} && ! -f $PACKAGE/manifest.json ]]; then
        echo "no finished package at $PACKAGE: the build first (or AFTER=<its final job> bash $SELF bench_downloads)" >&2
        exit 1
    fi
    [[ -z $LOGS ]] || mkdir -p "$LOGS"
    after=${AFTER:+afterok:$AFTER}
    jid=$(submit Eukore-bench_downloads ${SBATCH_BENCH_DOWNLOADS[@]+"${SBATCH_BENCH_DOWNLOADS[@]}"} \
        ${after:+--dependency=$after --kill-on-invalid-dep=yes} -- _bench_downloads)
    echo "bench_downloads: job $jid, into $BENCH. The benchmarks after it: AFTER=$jid bash $SELF benchmark"
    ;;
benchmark)  # the comparisons, the read benchmark and the figures (since 2026-11-17): a compute node's job
    need_bench
    # no benchmarks on a BENCH no downloads job filled, unless it waits for one (as `build` for the fetch)
    if [[ -z ${AFTER:-} && ! -f $BENCH/read_genomes/tests.tsv ]]; then
        echo "no downloads in $BENCH (its read_genomes/tests.tsv missing): bash $SELF bench_downloads first, the" \
            "benchmarks after it: AFTER=<its job id> bash $SELF benchmark" >&2
        exit 1
    fi
    [[ -z $LOGS ]] || mkdir -p "$LOGS"
    # afterany: a download that failed (a server down) leaves that reference out, not the benchmarks
    after=${AFTER:+afterany:$AFTER}
    jid=$(submit Eukore-benchmark ${SBATCH_BENCH[@]+"${SBATCH_BENCH[@]}"} \
        ${after:+--dependency=$after --kill-on-invalid-dep=yes} -- _benchmark)
    echo "benchmark: job $jid, the tables and figures into $BENCH_RESULTS"
    ;;
_bench_downloads)  # every download once in BENCH (kept: a rerun fetches only what is missing), the test genomes chosen
    need_bench
    activate
    export BENCH_ENV=active  # Eukore's environment (envs/eukore.yaml): no benchmarks' environment made in BENCH
    src=${SOURCES:-$WORK/sources}
    opts=(--genomes "${GEN:-$OUT/genomes}" --sources "$src")  # SILVA's and UNITE's files of its labels linked
    # the build's own NCBI taxonomy and BUSCO dataset, the package's versions, rather than downloads of other ones
    [[ ! -s $src/taxdump.tar.gz ]] || opts+=(--taxdump "$src/taxdump.tar.gz")
    [[ ! -d $src/eukaryota_odb12/hmms ]] || opts+=(--odb "$src/eukaryota_odb12")
    bash "$PDIR/benchmarks/eukore-bench-prep.sh" "$BENCH" "$PACKAGE" "${opts[@]}" \
        ${BENCH_DOWNLOADS_OPTS[@]+"${BENCH_DOWNLOADS_OPTS[@]}"}
    ;;
_benchmark)
    need_bench
    if [[ ! -f $PACKAGE/manifest.json ]]; then  # the final job it waited for ended without one
        echo "no finished package at $PACKAGE" >&2
        exit 1
    fi
    activate
    export BENCH_ENV=active
    src=${SOURCES:-$WORK/sources}
    opts=()
    [[ ! -s $src/taxdump.tar.gz ]] || opts+=(--taxdump "$src/taxdump.tar.gz")
    [[ ! -d $WORK/align ]] || opts+=(--align_cache "$WORK/align")  # the build's proteins on BUSCO's profiles
    if [[ -n $SCR ]] && mkdir -p "$SCR/bench"; then opts+=(--tmp "$SCR/bench"); fi
    bash "$PDIR/benchmarks/eukore-benchmark.sh" "$BENCH" "$PACKAGE" "$BENCH_RESULTS" ${opts[@]+"${opts[@]}"} \
        ${BENCH_OPTS[@]+"${BENCH_OPTS[@]}"}
    # every figure (since 2026-11-17; until then the paper's alone): Figure 1 and the supplementary ones
    # (RESULTS/figures), as PNG too where FIGURE_OPTS asks another format (the website takes PNG) ...
    bash "$PDIR/benchmarks/eukore-figures.sh" "$BENCH" "$PACKAGE" "$BENCH_RESULTS" \
        ${FIGURE_OPTS[@]+"${FIGURE_OPTS[@]}"}
    if [[ " ${FIGURE_OPTS[*]-} " == *" --format "* ]]; then
        bash "$PDIR/benchmarks/eukore-figures.sh" "$BENCH" "$PACKAGE" "$BENCH_RESULTS"
    fi
    # ... the overview with the package's counts, whole and as a slide (docs/figures/overview.py; the website's Home
    # shows website/images/ copies of them) ...
    for slide in "" --slide; do
        python3 "$PDIR/docs/figures/overview.py" --package "$PACKAGE" --out "$BENCH_RESULTS/figures" --no_marks $slide
    done
    # ... and the website's Benchmarks page: its tables and figures into the build's release (OUT/release/data)
    if [[ -d $OUT/release/data ]]; then
        PYTHONPATH=$PDIR/benchmarks${PYTHONPATH:+:$PYTHONPATH} python3 -m eukore_bench.site "$BENCH_RESULTS" --release "$OUT/release" --package "$PACKAGE"
    else
        echo "no $OUT/release/data (the build's release step): the website's benchmarks not written" >&2
    fi
    # the run in one file to look at elsewhere (since 2026-11-18)
    bench_bundle
    ;;
bundle)  # the benchmark run's evaluation bundle alone, from the results already in BENCH_RESULTS (since 2026-11-18)
    need_bench
    if [[ ! -d $BENCH_RESULTS ]]; then
        echo "no benchmark results at $BENCH_RESULTS: bash $SELF benchmark first" >&2
        exit 1
    fi
    [[ -z $LOGS ]] || mkdir -p "$LOGS"
    after=${AFTER:+afterany:$AFTER}
    jid=$(submit Eukore-bundle ${SBATCH_BENCH[@]+"${SBATCH_BENCH[@]}"} \
        ${after:+--dependency=$after --kill-on-invalid-dep=yes} -- _bundle)
    echo "bundle: job $jid, into $OUT/$(basename "$BENCH_RESULTS")_evaluation.tar.gz"
    ;;
_bundle)
    need_bench
    activate
    bench_bundle
    ;;
*)
    echo "unknown step: $STEP (fetch, build, final, amend, qc, sketch, bench_downloads, benchmark or bundle)" >&2
    exit 1
    ;;
esac
