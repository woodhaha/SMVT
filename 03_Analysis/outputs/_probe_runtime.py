"""Which interpreter on this box can actually render a matplotlib PDF?

Prints one line per interpreter and exits 0 only if savefig survived.
Run via: <python> _probe_runtime.py
"""
import os
import sys
import tempfile

ok = []
try:
    import matplotlib
    matplotlib.use("Agg")
    ok.append(f"matplotlib {matplotlib.__version__}")
except Exception as e:
    print(f"FAIL import matplotlib: {type(e).__name__}: {e}")
    sys.exit(2)

try:
    import pandas
    ok.append(f"pandas {pandas.__version__}")
except Exception as e:
    ok.append(f"pandas MISSING ({type(e).__name__})")

try:
    import fitz
    ok.append("pymupdf ok")
except Exception:
    ok.append("pymupdf MISSING")

try:
    from rdkit import Chem
    ok.append("rdkit ok")
except Exception:
    ok.append("rdkit MISSING")

try:
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    fig, ax = plt.subplots(figsize=(5.8, 2.4))
    ax.plot([1, 2, 3], [1, 4, 9])
    ax.set_xlabel("probe")
    p = os.path.join(tempfile.gettempdir(), f"probe_{os.getpid()}.pdf")
    with PdfPages(p) as pp:
        pp.savefig(fig, bbox_inches="tight")
    sz = os.path.getsize(p)
    plt.close("all")
    ok.append(f"savefig ok ({sz} B)")
    if sz < 500:
        print("FAIL tiny pdf")
        sys.exit(3)
except Exception as e:
    print(f"FAIL savefig: {type(e).__name__}: {e}")
    sys.exit(3)

print(f"PASS {sys.version.split()[0]} {sys.executable} :: " + ", ".join(ok))
sys.exit(0)
