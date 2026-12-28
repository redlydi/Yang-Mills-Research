Print[With[{q = (2(2 d + 1)^3 + (2 d - 1)^2)/(4 d^2 (2 d + 3) (2 d - 1)) /. d -> 4, u = Pi/(2 EllipticK[-1])}, {$Version, q, (1+q)/48, N[1+q,10], N[Table[(2 n+1) u, {n,0,3}], 11], N[(4.21-4.16)/Sqrt[0.12^2+0.11^2],5]}]]
Print[Module[{en, ab, c, k, ratio, v, w},
 en = 14 - 4 a - 24 b + 16 a^2 + 108 b^2;
 ab=First[Solve[{D[en,a]==0,D[en,b]==0},{a,b}]];
 c=1/(en /. ab); k=(1/2+2 c)/24;
 ratio=Together[k/(195/7168)];
 v=2 (Cosh[t]-1)+4 (Cosh[t/2]-1); w=12(Cosh[t/2]-1);
 {ab, en /. ab, c, k, N[k,12], ratio, FullSimplify[v-w-4(Cosh[t/2]-1)^2],Series[v,{t,0,4}], FullSimplify[en-149/12-16(a-1/8)^2-108(b-1/9)^2]}
]]
