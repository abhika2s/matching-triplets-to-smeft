(* ::Package:: *)

(* One-loop RGEs of the SM + general GM triplets + real singlet DM, Z2-odd triplets (Case 2 of the paper).
   1) copy the folder SMGMDM into  <SARAH>/Models/
   2) run this file in Mathematica (or:  wolframscript -file run_RGEs_SMGMDM.m)
   One model covers all three cases (real / complex / GM): the sub-models are obtained by setting couplings
   to zero afterwards.  Output: SMGMDM_RGEs_1L.m  (send this file back).                                   *)

$Path = Append[$Path, "C:\\Users\\Abhik\\Documents\\Softwares\\SARAH"];
<< SARAH`;

Start["SMGMDM"];
CalcRGEs[TwoLoop -> False];

(* {parameter, 1-loop beta, 2-loop beta};  d par / d log(mu) = beta1/(16 Pi^2) + ...  *)
out = {"BetaGauge" -> BetaGauge, "BetaYijk" -> BetaYijk, "BetaLijkl" -> BetaLijkl,
       "BetaTijk" -> BetaTijk, "BetaBij" -> BetaBij};
file = FileNameJoin[{Directory[], "SMGMDM_RGEs_1L.m"}];
Put[out, file];
Print["written: ", file];



