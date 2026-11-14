{"BetaGauge" -> {{g1, (41*g1^3)/10, 0}, {g2, (-17*g2^3)/6, 0}, 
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
 "BetaLijkl" -> {{LT, 2*(6*g2^4 + LHT^2 - 12*g2^2*LT + 11*LT^2), 0}, 
   {LHT, 6*g2^4 - (9*g1^2*LHT)/10 - (33*g2^2*LHT)/2 + 6*LH*LHT + 4*LHT^2 + 
     10*LHT*LT + 6*LHT*trace[Yd, Adj[Yd]] + 2*LHT*trace[Ye, Adj[Ye]] + 
     6*LHT*trace[Yu, Adj[Yu]], 0}, {LH, (27*g1^4)/100 + (9*g1^2*g2^2)/10 + 
     (9*g2^4)/4 - (9*g1^2*LH)/5 - 9*g2^2*LH + 12*LH^2 + 3*LHT^2 + 
     12*LH*trace[Yd, Adj[Yd]] + 4*LH*trace[Ye, Adj[Ye]] + 
     12*LH*trace[Yu, Adj[Yu]] - 12*trace[Yd, Adj[Yd], Yd, Adj[Yd]] - 
     4*trace[Ye, Adj[Ye], Ye, Adj[Ye]] - 12*trace[Yu, Adj[Yu], Yu, Adj[Yu]], 
    0}}, "BetaTijk" -> {{KHT, (-9*g1^2*KHT)/10 - (21*g2^2*KHT)/2 + 2*KHT*LH + 
     4*KHT*LHT + 6*KHT*trace[Yd, Adj[Yd]] + 2*KHT*trace[Ye, Adj[Ye]] + 
     6*KHT*trace[Yu, Adj[Yu]], 0}}, 
 "BetaBij" -> {{MT, 2*(KHT^2 - 6*g2^2*MT + 5*LT*MT + 2*LHT*mu2), 0}, 
   {mu2, 3*KHT^2 + 3*LHT*MT - (9*g1^2*mu2)/10 - (9*g2^2*mu2)/2 + 6*LH*mu2 + 
     6*mu2*trace[Yd, Adj[Yd]] + 2*mu2*trace[Ye, Adj[Ye]] + 
     6*mu2*trace[Yu, Adj[Yu]], 0}}}
