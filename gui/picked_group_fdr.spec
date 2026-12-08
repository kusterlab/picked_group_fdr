# -*- mode: python ; coding: utf-8 -*-
# PyInstaller build of the pipeline that the GUI (gui.json) runs:
#   pip install --no-deps . && pyinstaller --noconfirm gui/picked_group_fdr.spec
# writes dist/picked_group_fdr/ with the picked_group_fdr executable.
import os
import sys

from PyInstaller.utils.hooks import copy_metadata

root = os.path.dirname(SPECPATH)

binaries = []
if sys.platform == "win32":
    import llvmlite

    binaries.append((os.path.join(os.path.dirname(llvmlite.__file__), "binding", "llvmlite.dll"), "."))

a = Analysis(
    [os.path.join(SPECPATH, "cli.py")],
    binaries=binaries,
    datas=[
        (os.path.join(root, "matplotlib_mock"), "matplotlib_mock"),
        (os.path.join(root, "picked_group_fdr", "methods"), "picked_group_fdr/methods"),
    ]
    + copy_metadata("picked_group_fdr")  # for the version in the log
    + copy_metadata("mokapot"),  # mokapot sets __version__ from it
    hiddenimports=[
        "sklearn.utils._cython_blas",
        "sklearn.utils._typedefs",
        "sklearn.utils._heap",
        "sklearn.utils._sorting",
        "sklearn.utils._vector_sentinel",
        "sklearn.utils._weight_vector",
        "lxml._elementpath",
    ],
    excludes=["matplotlib"],
)
pyz = PYZ(a.pure)
exe = EXE(pyz, a.scripts, [], exclude_binaries=True, name="picked_group_fdr", console=True)
coll = COLLECT(exe, a.binaries, a.datas, name="picked_group_fdr")
