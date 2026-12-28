Clear[h,a,g]; a=13 h/36; g=h/9;
{Expand[4 h (a-a^3/6)-8(a-g)^2-18g^2],(8/3+4(11/100)^2/3)/(4(1-1/100)),N[(4h Sin[a]-8 Sin[a-g]^2-36(1-Cos[g]))/h^2 /. h->1/100,22],Sum[2^j/4^j,{j,0,Infinity}]}
