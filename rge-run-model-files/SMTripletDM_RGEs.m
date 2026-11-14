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
 "BetaLijkl" -> {{KapX, 4*EtaX*KapX - (27*g1^2*KapX)/10 - (21*g2^2*KapX)/2 + 
     4*KapX*Lambda1 + 8*KapX*LamHS + 4*KapX*sig1 + 6*KapX*sig2 + 
     4*KapE*conj[sig4] - 2*KapEX*conj[sig4] + 6*KapX*trace[Yd, Adj[Yd]] + 
     2*KapX*trace[Ye, Adj[Ye]] + 6*KapX*trace[Yu, Adj[Yu]], 0}, 
   {sig4, (-27*g1^2*sig4)/10 - (33*g2^2*sig4)/2 + 4*Lambda1*sig4 + 
     4*rho4*sig4 - 2*rho5*sig4 + 4*sig1*sig4 + 4*sig2*sig4 + 8*sig3*sig4 + 
     (4*KapE - 2*KapEX)*conj[KapX] + 6*sig4*trace[Yd, Adj[Yd]] + 
     2*sig4*trace[Ye, Adj[Ye]] + 6*sig4*trace[Yu, Adj[Yu]], 0}, 
   {rho3, 2*(2*EtaE^2 + 3*g2^4 - 12*g2^2*rho3 + 22*rho3^2 + 3*rho4^2 + 
      2*rho4*rho5 + rho5^2 + 2*sig3^2), 0}, 
   {EtaE, 16*EtaE^2 + KapE^2 + KapEX^2 - 4*EtaE*(3*g2^2 - 6*LamS - 5*rho3) + 
     6*EtaX*rho4 + 2*EtaX*rho5 + 4*LamHS*sig3, 0}, 
   {sig3, 3*g2^4 + KapE^2 + 4*EtaE*LamHS + 6*rho4*sig1 + 2*rho5*sig1 + 
     3*rho4*sig2 + rho5*sig2 - (9*g1^2*sig3)/10 - (33*g2^2*sig3)/2 + 
     12*Lambda1*sig3 + 20*rho3*sig3 + 8*sig3^2 + 4*sig4*conj[sig4] + 
     6*sig3*trace[Yd, Adj[Yd]] + 2*sig3*trace[Ye, Adj[Ye]] + 
     6*sig3*trace[Yu, Adj[Yu]], 0}, {LamS, 6*EtaE^2 + 3*EtaX^2 + 2*LamHS^2 + 
     72*LamS^2, 0}, {KapE, 8*EtaE*KapE - (9*g1^2*KapE)/10 - 
     (21*g2^2*KapE)/2 + 4*KapE*Lambda1 + 8*KapE*LamHS - 2*KapEX*sig2 + 
     8*KapE*sig3 + 8*KapX*sig4 + 8*conj[KapX]*conj[sig4] + 
     6*KapE*trace[Yd, Adj[Yd]] + 2*KapE*trace[Ye, Adj[Ye]] + 
     6*KapE*trace[Yu, Adj[Yu]], 0}, {LamHS, 3*KapE^2 - (9*g1^2*LamHS)/10 - 
     (9*g2^2*LamHS)/2 + 12*Lambda1*LamHS + 8*LamHS^2 + 24*LamHS*LamS + 
     6*EtaX*sig1 + 3*EtaX*sig2 + 12*EtaE*sig3 + 12*KapX*conj[KapX] + 
     6*LamHS*trace[Yd, Adj[Yd]] + 2*LamHS*trace[Ye, Adj[Ye]] + 
     6*LamHS*trace[Yu, Adj[Yu]], 0}, 
   {Lambda1, (27*g1^4)/200 + (9*g1^2*g2^2)/20 + (9*g2^4)/8 + KapE^2/2 - 
     (9*g1^2*Lambda1)/5 - 9*g2^2*Lambda1 + 24*Lambda1^2 + 2*LamHS^2 + 
     3*sig1^2 + 3*sig1*sig2 + (5*sig2^2)/4 + 6*sig3^2 + 2*KapX*conj[KapX] + 
     2*sig4*conj[sig4] + 12*Lambda1*trace[Yd, Adj[Yd]] + 
     4*Lambda1*trace[Ye, Adj[Ye]] + 12*Lambda1*trace[Yu, Adj[Yu]] - 
     6*trace[Yd, Adj[Yd], Yd, Adj[Yd]] - 2*trace[Ye, Adj[Ye], Ye, Adj[Ye]] - 
     6*trace[Yu, Adj[Yu], Yu, Adj[Yu]], 0}, 
   {sig2, (36*g1^2*g2^2)/5 - 2*KapE*KapEX - (9*g1^2*sig2)/2 - 
     (33*g2^2*sig2)/2 + 4*Lambda1*sig2 + 4*rho1*sig2 + 8*rho2*sig2 + 
     8*sig1*sig2 + 4*sig2^2 + 8*KapX*conj[KapX] + 4*sig4*conj[sig4] + 
     6*sig2*trace[Yd, Adj[Yd]] + 2*sig2*trace[Ye, Adj[Ye]] + 
     6*sig2*trace[Yu, Adj[Yu]], 0}, 
   {rho5, 6*g2^4 - KapEX^2 - (18*g1^2*rho5)/5 - 24*g2^2*rho5 + 4*rho1*rho5 + 
     8*rho3*rho5 + 16*rho4*rho5 + 10*rho5^2 - 2*sig4*conj[sig4], 0}, 
   {rho4, 4*EtaE*EtaX + 6*g2^4 + KapEX^2 - (18*g1^2*rho4)/5 - 24*g2^2*rho4 + 
     16*rho1*rho4 + 12*rho2*rho4 + 20*rho3*rho4 + 8*rho4^2 + 4*rho1*rho5 + 
     4*rho2*rho5 + 4*rho3*rho5 + 2*rho5^2 + 4*sig1*sig3 + 2*sig2*sig3 + 
     2*sig4*conj[sig4], 0}, {KapEX, 8*EtaE*KapEX + 8*EtaX*KapEX - 
     (18*g1^2*KapEX)/5 - 18*g2^2*KapEX + 4*KapEX*rho1 + 8*KapEX*rho2 + 
     8*KapEX*rho4 - 4*KapEX*rho5 - 2*KapE*sig2 - 4*KapX*sig4 - 
     4*conj[KapX]*conj[sig4], 0}, {EtaX, 8*EtaX^2 - (18*EtaX*g1^2)/5 + 
     4*EtaX*(-3*g2^2 + 6*LamS + 4*rho1 + 3*rho2) + 
     2*(KapEX^2 + 6*EtaE*rho4 + 2*EtaE*rho5 + 2*LamHS*sig1 + LamHS*sig2) + 
     4*KapX*conj[KapX], 0}, {sig1, (27*g1^4)/25 - (18*g1^2*g2^2)/5 + 6*g2^4 + 
     KapE*KapEX + 4*EtaX*LamHS - (9*g1^2*sig1)/2 - (33*g2^2*sig1)/2 + 
     12*Lambda1*sig1 + 16*rho1*sig1 + 12*rho2*sig1 + 4*sig1^2 + 
     4*Lambda1*sig2 + 6*rho1*sig2 + 2*rho2*sig2 + sig2^2 + 12*rho4*sig3 + 
     4*rho5*sig3 + 2*sig4*conj[sig4] + 6*sig1*trace[Yd, Adj[Yd]] + 
     2*sig1*trace[Ye, Adj[Ye]] + 6*sig1*trace[Yu, Adj[Yu]], 0}, 
   {rho2, -6*g2^4 + KapEX^2 + (36*g1^2*(2*g2^2 - rho2))/5 - 24*g2^2*rho2 + 
     24*rho1*rho2 + 18*rho2^2 - 2*rho5^2 + sig2^2, 0}, 
   {rho1, 2*EtaX^2 + (54*g1^4)/25 + 15*g2^4 - KapEX^2/2 - 24*g2^2*rho1 + 
     28*rho1^2 - (36*g1^2*(g2^2 + rho1))/5 + 24*rho1*rho2 + 6*rho2^2 + 
     6*rho4^2 + 4*rho4*rho5 + 3*rho5^2 + 2*sig1^2 + 2*sig1*sig2, 0}}, 
 "BetaTijk" -> {}, "BetaBij" -> 
  {{MS2, 4*(3*EtaE*mE2 + 2*LamHS*mH2 + 6*LamS*MS2 + 3*EtaX*mX2), 0}, 
   {mE2, 4*(-3*g2^2*mE2 + EtaE*MS2 + 5*mE2*rho3 + 3*mX2*rho4 + mX2*rho5 + 
      2*mH2*sig3), 0}, {mH2, (-9*g1^2*mH2)/10 - (9*g2^2*mH2)/2 + 
     12*Lambda1*mH2 + 2*LamHS*MS2 + 6*mX2*sig1 + 3*mX2*sig2 + 6*mE2*sig3 + 
     6*mH2*trace[Yd, Adj[Yd]] + 2*mH2*trace[Ye, Adj[Ye]] + 
     6*mH2*trace[Yu, Adj[Yu]], 0}, {mX2, 2*EtaX*MS2 - (18*g1^2*mX2)/5 + 
     2*(-6*g2^2*mX2 + 8*mX2*rho1 + 6*mX2*rho2 + 3*mE2*rho4 + mE2*rho5 + 
       2*mH2*sig1 + mH2*sig2), 0}}}
