{"BetaGauge" -> {{g1, (47*g1^3)/10, 0}, {g2, (-13*g2^3)/6, 0}, 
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
 "BetaLijkl" -> {{sig4, (-27*g1^2*sig4)/10 - (33*g2^2*sig4)/2 + 
     4*Lambda1*sig4 + 4*rho4*sig4 - 2*rho5*sig4 + 4*sig1*sig4 + 4*sig2*sig4 + 
     8*sig3*sig4 + 6*sig4*trace[Yd, Adj[Yd]] + 2*sig4*trace[Ye, Adj[Ye]] + 
     6*sig4*trace[Yu, Adj[Yu]], 0}, 
   {rho3, 2*(3*g2^4 - 12*g2^2*rho3 + 22*rho3^2 + 3*rho4^2 + 2*rho4*rho5 + 
      rho5^2 + 2*sig3^2), 0}, {sig3, 3*g2^4 + 6*rho4*sig1 + 2*rho5*sig1 + 
     3*rho4*sig2 + rho5*sig2 - (9*g1^2*sig3)/10 - (33*g2^2*sig3)/2 + 
     12*Lambda1*sig3 + 20*rho3*sig3 + 8*sig3^2 + 4*sig4*conj[sig4] + 
     6*sig3*trace[Yd, Adj[Yd]] + 2*sig3*trace[Ye, Adj[Ye]] + 
     6*sig3*trace[Yu, Adj[Yu]], 0}, 
   {Lambda1, (27*g1^4)/200 + (9*g1^2*g2^2)/20 + (9*g2^4)/8 - 
     (9*g1^2*Lambda1)/5 - 9*g2^2*Lambda1 + 24*Lambda1^2 + 3*sig1^2 + 
     3*sig1*sig2 + (5*sig2^2)/4 + 6*sig3^2 + 2*sig4*conj[sig4] + 
     12*Lambda1*trace[Yd, Adj[Yd]] + 4*Lambda1*trace[Ye, Adj[Ye]] + 
     12*Lambda1*trace[Yu, Adj[Yu]] - 6*trace[Yd, Adj[Yd], Yd, Adj[Yd]] - 
     2*trace[Ye, Adj[Ye], Ye, Adj[Ye]] - 6*trace[Yu, Adj[Yu], Yu, Adj[Yu]], 
    0}, {sig2, (36*g1^2*g2^2)/5 - (9*g1^2*sig2)/2 - (33*g2^2*sig2)/2 + 
     4*Lambda1*sig2 + 4*rho1*sig2 + 8*rho2*sig2 + 8*sig1*sig2 + 4*sig2^2 + 
     4*sig4*conj[sig4] + 6*sig2*trace[Yd, Adj[Yd]] + 
     2*sig2*trace[Ye, Adj[Ye]] + 6*sig2*trace[Yu, Adj[Yu]], 0}, 
   {rho5, 6*g2^4 - (18*g1^2*rho5)/5 - 24*g2^2*rho5 + 
     2*rho5*(2*rho1 + 4*rho3 + 8*rho4 + 5*rho5) - 2*sig4*conj[sig4], 0}, 
   {rho4, 6*g2^4 - (18*g1^2*rho4)/5 - 24*g2^2*rho4 + 16*rho1*rho4 + 
     12*rho2*rho4 + 20*rho3*rho4 + 8*rho4^2 + 4*rho1*rho5 + 4*rho2*rho5 + 
     4*rho3*rho5 + 2*rho5^2 + 4*sig1*sig3 + 2*sig2*sig3 + 2*sig4*conj[sig4], 
    0}, {sig1, (27*g1^4)/25 - (18*g1^2*g2^2)/5 + 6*g2^4 - (9*g1^2*sig1)/2 - 
     (33*g2^2*sig1)/2 + 12*Lambda1*sig1 + 16*rho1*sig1 + 12*rho2*sig1 + 
     4*sig1^2 + 4*Lambda1*sig2 + 6*rho1*sig2 + 2*rho2*sig2 + sig2^2 + 
     12*rho4*sig3 + 4*rho5*sig3 + 2*sig4*conj[sig4] + 
     6*sig1*trace[Yd, Adj[Yd]] + 2*sig1*trace[Ye, Adj[Ye]] + 
     6*sig1*trace[Yu, Adj[Yu]], 0}, 
   {rho2, -6*g2^4 + (36*g1^2*(2*g2^2 - rho2))/5 - 24*g2^2*rho2 + 
     24*rho1*rho2 + 18*rho2^2 - 2*rho5^2 + sig2^2, 0}, 
   {rho1, (54*g1^4)/25 + 15*g2^4 - 24*g2^2*rho1 + 28*rho1^2 - 
     (36*g1^2*(g2^2 + rho1))/5 + 24*rho1*rho2 + 6*rho2^2 + 6*rho4^2 + 
     4*rho4*rho5 + 3*rho5^2 + 2*sig1^2 + 2*sig1*sig2, 0}}, 
 "BetaTijk" -> {{mu2, (-27*g1^2*mu2)/10 - (21*g2^2*mu2)/2 + 4*Lambda1*mu2 + 
     4*mu2*sig1 + 6*mu2*sig2 + (4*mu1 - 2*mu3)*conj[sig4] + 
     6*mu2*trace[Yd, Adj[Yd]] + 2*mu2*trace[Ye, Adj[Ye]] + 
     6*mu2*trace[Yu, Adj[Yu]], 0}, {mu1, (-9*g1^2*mu1)/10 - (21*g2^2*mu1)/2 + 
     4*Lambda1*mu1 - 2*mu3*sig2 + 8*mu1*sig3 + 8*mu2*sig4 + 
     8*conj[mu2]*conj[sig4] + 6*mu1*trace[Yd, Adj[Yd]] + 
     2*mu1*trace[Ye, Adj[Ye]] + 6*mu1*trace[Yu, Adj[Yu]], 0}, 
   {mu3, (-18*g1^2*mu3)/5 - 18*g2^2*mu3 + 4*mu3*rho1 + 8*mu3*rho2 + 
     8*mu3*rho4 - 4*mu3*rho5 - 2*mu1*sig2 - 4*mu2*sig4 - 
     4*conj[mu2]*conj[sig4], 0}}, 
 "BetaBij" -> {{mE2, 2*(-6*g2^2*mE2 + mu1^2 + mu3^2 + 10*mE2*rho3 + 
      6*mX2*rho4 + 2*mX2*rho5 + 4*mH2*sig3), 0}, 
   {mH2, (-9*g1^2*mH2)/10 - (9*g2^2*mH2)/2 + 12*Lambda1*mH2 + 3*mu1^2 + 
     6*mX2*sig1 + 3*mX2*sig2 + 6*mE2*sig3 + 12*mu2*conj[mu2] + 
     6*mH2*trace[Yd, Adj[Yd]] + 2*mH2*trace[Ye, Adj[Ye]] + 
     6*mH2*trace[Yu, Adj[Yu]], 0}, {mX2, 2*mu3^2 - (18*g1^2*mX2)/5 - 
     12*g2^2*mX2 + 16*mX2*rho1 + 12*mX2*rho2 + 6*mE2*rho4 + 2*mE2*rho5 + 
     4*mH2*sig1 + 2*mH2*sig2 + 4*mu2*conj[mu2], 0}}}
