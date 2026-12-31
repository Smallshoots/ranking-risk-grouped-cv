"""Replay finite arithmetic only. Python 3.12, stdlib, archived scores, no network or new training."""
import hashlib
import json
import subprocess
import sys
from fractions import Fraction as F
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
CHECKS = {
    "theory/budget.py": "94d8a67d7fb387a79a89cfec673bbe3c758dddc3ea290a57f16d74875fe2a4af",
    "theory/coefficients.py": "f73396ec12ae016db212c4e6179af7d31e5b18b65b488ec3bdf1ef17eba3cd61",
    "theory/concentration.py": "38e0333258fd059ccdb256311453e5514f3efb13b7b00c07f96e1efdd77f880d",
    "theory/finite36.py": "2b37985f6905d6ca8a9df709e8d905acbf5950c3376403ad2487b62757eac558",
    "theory/fourth.py": "b3665364004561f152dd275f209738ad0b8f8e467d275225420b78ed1dbe8349",
    "theory/links.py": "870d1bbea517345c3d861d2302a6573bcce50f74f2ae4c8a356f009cf1857f2d",
    "theory/projection.py": "e6a75a9555d24e8767befb3e2a6ae8b904d37ad2e087581368546d7dbc11fe09",
    "theory/records36.py": "f15c3590c7098ffa699021b0996293fd799d61c6d9a1f882c4034f67d1487dea",
    "activity_21.csv": "871f42d56944fd8aa6a6853da35eedc39619e2348754d27a913ee68470df5b12",
    "schedules.json": "0f4991b69643025cdb89b8a323cfdf716fd915e5b1c584f37fd8d5b0756df07d"
}


def verify_algebra():
    # The difference-ratio polynomials have degree at most 2 in each of q,k.
    # A 3 x 3 grid verifies the identities after clearing their denominators.
    for q in (6, 7, 8):
        for k in (2, 3, 4):
            a, b, c = (comb(q, k-j) for j in (0, 1, 2))
            assert (a-b)*(q-k+1) == a*(q-2*k+1)
            assert (a-2*b+c)*(q-k+1)*(q-k+2) == a*((q+2-2*k)**2-q-2)
    # The two probability coefficients are represented by positive magnitudes
    # after division by phi(sqrt(3/8)) / (24 sqrt(3)). Signs fixed analytically.
    x2 = F(3, 8)
    v = F(3, 4)
    square_triangle = (1-x2)**2 * 24**2 * 3 / (64*v**3)
    square_aux = F(2)*x2 * 24**2 * 3 / (256*v**2)
    assert (square_triangle, square_aux) == (25, 9)
    assert F(5, 3*6) == F(5, 18)
    assert F(5, 4) - 3*F(1, 8)*F(3, 2) == F(11,16)
    # epsilon_* = 2/(336 beta a sqrt(v_o)), with a sqrt(v_o) = 8/sqrt(2).
    beta = 1-F(4)/F(208, 21)
    eps = F(2, 336*8)/beta
    assert eps == F(13, 10416)
    assert 0 < F(1,1000)**2 < 2*eps**2
    # Constants written in the basis 1, sqrt(6).
    assert (9*(9**2*2+12**2*3), 9*2*9*12+18) == (5346, 1962)
    assert (144**2)*3 == 62208
    # Cubic difference identity. Both sides have degree at most 3 per variable.
    for x in range(-1, 3):
        for y in range(-1, 3):
            assert 2*(x**3-y**3) == 3*(x-y)*(x*x+y*y) - (x-y)**3
    return "Two binomial differences, three-round and eight-round coefficients, fourth-moment constants and cubic identity passed."


def replay():
    if not __debug__:
        raise RuntimeError("Enable assertions for verification.")
    parts = []
    for filename, expected in CHECKS.items():
        path = HERE / filename
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if digest != expected:
            raise ValueError(f"File differs from the packaged version: {filename}")
        if path.suffix != ".py":
            continue
        result = subprocess.run([sys.executable, "-I", "-B", "-X", "utf8", str(path)],
                                cwd=path.parent, text=True, encoding="utf-8",
                                capture_output=True, check=False)
        if result.returncode:
            raise RuntimeError(filename + "\n" + result.stdout + "\n" + result.stderr)
        parts.append({"file": filename, "sha256": digest, "exit": result.returncode,
                      "stdout": result.stdout.splitlines(), "stderr": result.stderr.splitlines()})
    # Connect the direct classifier counts to the schedule distributions.
    rows = {Path(p["file"]).stem: "\n".join(p["stdout"]) for p in parts}
    full = json.loads(rows["records36"])
    hist = json.loads(rows["finite36"])
    cert = json.loads(rows["projection"])
    assert all(o["ok"] for o in [full, hist, cert])
    assert hist["mean_pp"] == full["records"]["mu_percentage_points"]
    assert hist["variance_slope_in_count_units"] == full["moments"]["Var_S_slope"]
    assert hist["grid"]["variance"] == full["moments"]["Var_S_intercept"]
    assert cert["certified_integer_lead"] == 213
    assert "patterns=27 order_sensitive=6" in rows["concentration"]
    assert "variance cap coefficient=3/2" in rows["concentration"]
    assert "Ties: 3. Strict reversals: 0." in rows["budget"]
    assert "PASS. Minimum universal budgets per learner: 21" in rows["budget"]
    return {"scope": "finite identities only", "local_algebra": verify_algebra(),
            "checks": parts, "ok": True}


if __name__ == "__main__":
    print(json.dumps(replay(), ensure_ascii=False, indent=2))
