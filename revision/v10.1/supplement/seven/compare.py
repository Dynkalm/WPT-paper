"""Evaluate the alternative pair on the seven-path example in Fig. 7(b)."""
from pathlib import Path
from math import isqrt
from fractions import Fraction
import json
import verify as v

p=Path(__file__).resolve().parent
link=json.loads((p/"link.json").read_text(encoding="utf-8-sig"))
D=v.D
b=[isqrt(q.numerator*D*D//q.denominator) for q in map(Fraction,link["b2"])]
u=v.unit([isqrt(D*D//2)*int(j in [0,6]) for j in range(16)])
alt=v.trace(b,v.degree(b),u,"pair 0 and 6",False)
print("Alternative trajectory length",alt["steps"])
# A feasible normalized ray at the indicated center supplies the lower bound.
out=v.check(link["b2"],alt["u_D"])
print("Leading pair",out["pair"])
print("DC shortfall lower bound (%)",out["loss_percent_floor_e8"]/1e8)
assert out["loss_percent_floor_e8"]>=137360000
