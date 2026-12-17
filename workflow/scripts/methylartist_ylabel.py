"""
Run methylartist with a y-axis label on the bottom panel of its figure, which
methylartist itself has no option for (e.g. the per-copy profiles of
methylartist composite).

    python methylartist_ylabel.py LABEL COMMAND [ARGS...]

runs "methylartist COMMAND ARGS..." and, when it saves the figure, sets LABEL
as the y-axis label of its last axes. Methylartist is run as the __main__
module of this process (not via runpy), so that its multiprocessing workers can
find its functions.
"""

import shutil
import sys

import __main__
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

label = sys.argv[1]
script = shutil.which("methylartist")
if script is None:
    sys.exit("ERROR: methylartist not found")

_savefig = plt.savefig


def savefig(*args, **kwargs):
    """Label the bottom panel, then save as methylartist asked."""
    plt.gcf().axes[-1].set_ylabel(label)
    return _savefig(*args, **kwargs)


plt.savefig = savefig
sys.argv = [script] + sys.argv[2:]
__main__.__file__ = script
with open(script) as f:
    code = compile(f.read(), script, "exec")
exec(code, __main__.__dict__)
