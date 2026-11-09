(* ::Package:: *)

(* Two-loop RGEs of the SM + real triplet with SARAH.
   1) copy the folder SMRealTriplet into  <SARAH>/Models/
   2) edit the SARAH path below, then run this file in Mathematica
      (or:  wolframscript -file run_RGEs.m)                                          *)

$Path = Append[$Path, "C:\\Users\\Abhik\\Documents\\Softwares\\SARAH"];          (* <-- edit: folder that contains SARAH.m *)
<< SARAH`;

Start["SMRealTriplet"];
CalcRGEs[TwoLoop -> False];

(* Each list entry is {parameter, 1-loop beta, 2-loop beta}.
   SARAH convention: d par / d log(mu) = beta1/(16 Pi^2) + beta2/(16 Pi^2)^2,
   i.e. the loop factors are NOT included in beta1, beta2.                              *)
out = {"BetaGauge" -> BetaGauge, "BetaYijk" -> BetaYijk, "BetaLijkl" -> BetaLijkl,
       "BetaTijk" -> BetaTijk, "BetaBij" -> BetaBij};

file = FileNameJoin[{Directory[], "SMRealTriplet_RGEs.m"}];
Put[out, file];
Print["written: ", file];




