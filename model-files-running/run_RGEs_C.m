(* ::Package:: *)

(* Two-loop RGEs of the SM + complex triplet and of the (general) Georgi-Machacek model with SARAH.
   1) copy the folders SMComplexTriplet and SMGM into  <SARAH>/Models/
   2) run this file in Mathematica (or:  wolframscript -file run_RGEs_complex_GM.m)
   SARAH is restarted between the two models with Quit[] -> run the two blocks in separate kernels:
   in a notebook, evaluate block A, then Evaluation > Quit Kernel, then block B.
   With wolframscript, split the file into two files at the marked line.                           *)

$Path = Append[$Path, "C:\\Users\\Abhik\\Documents\\Softwares\\SARAH"];
<< SARAH`;

Start["SMComplexTriplet"];
CalcRGEs[TwoLoop -> False];

out = {"BetaGauge" -> BetaGauge, "BetaYijk" -> BetaYijk, "BetaLijkl" -> BetaLijkl,
       "BetaTijk" -> BetaTijk, "BetaBij" -> BetaBij};
file = FileNameJoin[{Directory[], "SMComplexTriplet_RGEs.m"}];
Put[out, file];
Print["written: ", file];




