Clear[x, z, t, s, h, k, d, b, j];
h[x_] := Exp[-z Cos[x]/3];
op = FullSimplify[-(h''[x] + (2 Cot[x] - z Sin[x]) h'[x])/h[x], 0 < x < Pi && z > 0];
gap = FullSimplify[op + 2 Csc[x]^2 - (Sqrt[2] Csc[x] - Sqrt[2] z Sin[x]/3)^2, 0 < x < Pi && z > 0];
w[t_] := d Cos[k t] + b Cos[t] + Sin[k t] Sin[t];
{ $Version, op, gap, w''[0], Integrate[t^(-1/2) Exp[-s t^2], {t,0,Infinity}, Assumptions -> s>0], Sum[2^j/4^j, {j,0,Infinity}],Integrate[Sin[x]^2 Cos[x]^2,{x,0,Pi}]/Integrate[Sin[x]^2,{x,0,Pi}] }
