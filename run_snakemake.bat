@echo off
REM ==============================================================================
REM run_snakemake.bat — Windows batch launcher for the AD-PD Snakemake pipeline
REM Usage: run_snakemake.bat [dry|force|dag] [cores]
REM   (no arg) : run the pipeline (skips already-complete steps)
REM   dry       : dry-run — show what would execute without running
REM   force     : force re-run ALL steps from scratch
REM   dag       : generate DAG visualization (requires graphviz)
REM   4/8/16    : use specified number of cores (default 8)
REM ==============================================================================

setlocal
set "SN_DIR=D:\on going\project on the GO\ad-pd\pd-ad 3"
set "LOG_DIR=%SN_DIR%\logs"

if not exist "%LOG_DIR%" mkdir "%LOG_DIR%"
cd /d "%SN_DIR%"

set CORES=8
set MODE=run

:parse_args
if "%1"=="" goto exec
if "%1"=="dry" (set MODE=dry) & shift & goto parse_args
if "%1"=="force" (set MODE=force) & shift & goto parse_args
if "%1"=="dag" (set MODE=dag) & shift & goto parse_args
REM treat as core count
echo %1|findstr /r "^[0-9]*$" >nul && (set CORES=%1) & shift & goto parse_args
shift & goto parse_args

:exec
if "%MODE%"=="dry" (
    echo === DRY RUN (%CORES% cores) ===
    snakemake --cores %CORES% -n --printshellcmds
    goto :end
)

if "%MODE%"=="force" (
    echo === FORCE ALL (fresh run, %CORES% cores) ===
    snakemake --cores %CORES% --forceall --keep-going 2>&1 | tee "%LOG_DIR%\pipeline_run_force.log"
    goto :check
)

if "%MODE%"=="dag" (
    echo === Generating DAG ===
    snakemake --cores 1 --dag | dot -Tpdf > "%LOG_DIR%\pipeline_dag.pdf"
    echo DAG saved to: %LOG_DIR%\pipeline_dag.pdf
    goto :end
)

REM Default: incremental run
echo === RUNNING PIPELINE (skip completed, %CORES% cores) ===
snakemake --cores %CORES% --keep-going 2>&1 | tee "%LOG_DIR%\pipeline_run.log"

:check
if %ERRORLEVEL% EQU 0 (
    echo.
    echo =============================================
    echo PIPELINE COMPLETE
    echo Results in: %SN_DIR%\result 6-10\
    echo =============================================
) else (
    echo.
    echo =============================================
    echo PIPELINE FAILED — Check logs\
    echo =============================================
)

:end
endlocal
