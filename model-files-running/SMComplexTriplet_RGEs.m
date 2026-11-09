{"BetaGauge" -> {{g1, (47*g1^3)/10, 0}, {g2, (-5*g2^3)/2, 0}, 
   {g3, -7*g3^3, 0}}, "BetaYijk" -> 
  {{Yu[i1, i2], ((-17*g1^2)/20 - (9*g2^2)/4 - 8*g3^2 + 3*trace[Yd, Adj[Yd]] + 
       trace[Ye, Adj[Ye]] + 3*trace[Yu, Adj[Yu]])*Yu[i1, i2] - 
     (3*(MatMul[Yu, Adj[Yd], Yd][i1, i2] - MatMul[Yu, Adj[Yu], Yu][i1, i2]))/
      2, 0}, {Yd[i1, i2], 
    (-((g1^2 + 9*g2^2 + 32*g3^2 - 12*trace[Yd, Adj[Yd]] - 
         4*trace[Ye, Adj[Ye]] - 12*trace[Yu, Adj[Yu]])*Yd[i1, i2]) + 
      6*(MatMul[Yd, Adj[Yd], Yd][i1, i2] - MatMul[Yd, Adj[Yu], Yu][i1, i2]))/
     4, 0}, {Ye[i1, i2], ((-9*g1^2)/4 - (9*g2^2)/4 + 3*trace[Yd, Adj[Yd]] + 
       trace[Ye, Adj[Ye]] + 3*trace[Yu, Adj[Yu]])*Ye[i1, i2] + 
     (3*MatMul[Ye, Adj[Ye], Ye][i1, i2])/2, 0}}, 
 "BetaLijkl" -> {{LH, (27*g1^4)/100 + (9*g1^2*g2^2)/10 + (9*g2^4)/4 - 
     (9*g1^2*LH)/5 - 9*g2^2*LH + 12*LH^2 + (3*LHT^2)/2 - (3*LHT*LHT2)/2 + 
     (5*LHT2^2)/8 + 12*LH*trace[Yd, Adj[Yd]] + 4*LH*trace[Ye, Adj[Ye]] + 
     12*LH*trace[Yu, Adj[Yu]] - 12*trace[Yd, Adj[Yd], Yd, Adj[Yd]] - 
     4*trace[Ye, Adj[Ye], Ye, Adj[Ye]] - 12*trace[Yu, Adj[Yu], Yu, Adj[Yu]], 
    0}, {LHT, (-54*g1^4)/25 - (36*g1^2*g2^2)/5 - 12*g2^4 - (9*g1^2*LHT)/2 - 
     (33*g2^2*LHT)/2 + 6*LH*LHT - 2*LHT^2 - 2*LH*LHT2 - LHT2^2/2 - 8*LHT*LT + 
     3*LHT2*LT + 12*LHT*LT2 - 6*LHT2*LT2 + 6*LHT*trace[Yd, Adj[Yd]] + 
     2*LHT*trace[Ye, Adj[Ye]] + 6*LHT*trace[Yu, Adj[Yu]], 0}, 
   {LHT2, (-72*g1^2*g2^2)/5 - (9*g1^2*LHT2)/2 - (33*g2^2*LHT2)/2 + 
     2*LH*LHT2 - 4*LHT*LHT2 + 2*LHT2^2 - 2*LHT2*LT + 
     6*LHT2*trace[Yd, Adj[Yd]] + 2*LHT2*trace[Ye, Adj[Ye]] + 
     6*LHT2*trace[Yu, Adj[Yu]], 0}, {LT, (-108*g1^4)/25 - 27*g2^4 - LHT^2 + 
     LHT*LHT2 - LHT2^2/8 + (36*g1^2*(g2^2 - LT))/5 - 24*g2^2*LT - 14*LT^2 + 
     24*LT*LT2 - 12*LT2^2, 0}, {LT2, -3*g2^4 + LHT2^2/8 + 
     (36*g1^2*(g2^2 - LT2))/5 - 24*g2^2*LT2 - 12*LT*LT2 + 18*LT2^2, 0}}, 
 "BetaTijk" -> {{KHT, (-27*g1^2*KHT)/10 - (21*g2^2*KHT)/2 + 2*KHT*LH - 
     2*KHT*LHT - KHT*LHT2 + 6*KHT*trace[Yd, Adj[Yd]] + 
     2*KHT*trace[Ye, Adj[Ye]] + 6*KHT*trace[Yu, Adj[Yu]], 0}}, 
 "BetaBij" -> {{mu2, (-3*LHT*MT)/2 + (3*LHT2*MT)/4 - (9*g1^2*mu2)/10 - 
     (9*g2^2*mu2)/2 + 6*LH*mu2 + 12*KHT*conj[KHT] + 
     6*mu2*trace[Yd, Adj[Yd]] + 2*mu2*trace[Ye, Adj[Ye]] + 
     6*mu2*trace[Yu, Adj[Yu]], 0}, 
   {MT, (-18*g1^2*MT)/5 + 2*(-6*g2^2*MT - 4*LT*MT + 6*LT2*MT - 2*LHT*mu2 + 
       LHT2*mu2) + 8*KHT*conj[KHT], 0}}}
