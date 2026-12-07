# Entry point of the PyInstaller build of the pipeline that the GUI runs
# (see picked_group_fdr.spec): picked_group_fdr <arguments>, the arguments
# of python -m picked_group_fdr.pipeline.pipeline.
import multiprocessing
import sys

if __name__ == "__main__":
    # worker processes start by re-running this executable
    multiprocessing.freeze_support()
    # the GUI reads the output through a pipe: show it as it comes, in UTF-8
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", errors="replace", line_buffering=True)
    # matplotlib is left out of the build; only figures, which the GUI does not make, need it
    sys.modules["matplotlib"] = __import__("matplotlib_mock")
    from picked_group_fdr.pipeline.pipeline import main

    main(sys.argv[1:])
