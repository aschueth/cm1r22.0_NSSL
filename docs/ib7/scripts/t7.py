"""short box for the 2-Hz study:  python t7.py <name> <A|B> [KEY=VAL ...]   (env IB7_* passed through)"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "tests"))
import test_ib7 as T
S = os.path.dirname(os.path.abspath(__file__))
DBG = os.environ["EXE"]          # the debug build (experiments.patch applied)
T.NX = 128; T.X0 = -T.NX * T.DX / 2; T.XC = T.X0 + T.DX * float(os.environ.get("XCELL", "31")) + T.HX
T.TMAX = float(os.environ.get("TMAX", "20")); T.TSTAT = 10.0
T.IB1, T.IB2 = int(round((T.XC - T.HX - T.X0) / T.DX)), int(round((T.XC + T.HX - T.X0) / T.DX)) - 1
T.IM = (T.IB1 + T.IB2) // 2
T.PROBES = dict(front=(3, T.JM, T.IB1 - 2), side=(3, T.JB1 - 2, T.IM), roof=(T.KB2 + 2, T.JM, T.IM),
                wake=(3, T.JM, T.IB2 + 6), far=(25, T.NY // 8, (T.IB1 + T.NX // 2) % T.NX))
T.BOX.update(nx=T.NX, timax=T.TMAX, rstfrq=-1.0)
def setup():
    os.environ.setdefault("IB7_DBG", "1"); os.environ["IB7_DBGJ"] = str(T.JM + 1); os.environ["IB7_DBGK"] = "4"
if __name__ == "__main__":
    name, kind = sys.argv[1], sys.argv[2]
    extra = {}
    for kv in sys.argv[3:]:
        k, v = kv.split("="); extra[k] = eval(v)
    setup()
    s = dict(T.BOX, **extra)
    if kind == "B": s.update(T.MOVE)
    T.go(name, s, exe=DBG, np_=1)
