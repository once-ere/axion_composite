(* ::Package:: *)
(* survey_notebook_definitions.wl -- PROJECT axion_composite, Stage 1 (MASTER provenance of the symbols).

   WHAT IT DOES
     For every Wolfram notebook (a file whose name ends in .nb) in the project folder it imports the INPUT cells as held
     expressions (nothing is evaluated), keeps the assignments  lhs = rhs  and  lhs := rhs, and writes
     one line per defined name:   name  :=  <first 90 characters of the right-hand side>.
     These lists were read to identify the notation of each notebook (which symbol means what).

   WHY THE OUTPUT IS NOT IN THE REPOSITORY
     The notebooks are private inputs of the author; their content is not committed.  The lists are
     therefore written OUTSIDE the repository, to the folder given by the environment variable
     SURVEY_OUT (default: the folder axion_survey in the temporary folder of the system).  Only this program is committed.

   LIMITATIONS (stated in the provenance of the MASTER document)
     * Only input cells are read; output cells and text cells are not.
     * For a left-hand side such as Subscript[x, a] or x^a the name printed is the head (Subscript,
       Power, ...), not x; such lines were read together with their right-hand side.

   HOW TO RUN
       wolframscript -file code/wolfram/survey_notebook_definitions.wl
   It prints, for each notebook, the number of input cells and of definitions found.
*)
root = DirectoryName[DirectoryName[DirectoryName[ExpandFileName[$InputFileName]]]];
outDir = With[{e = Environment["SURVEY_OUT"]}, If[StringQ[e], e, FileNameJoin[{$TemporaryDirectory, "axion_survey"}]]];
If[! DirectoryQ[outDir], CreateDirectory[outDir]];
files = FileNames["*.nb", root];
Do[
  Module[{ex, defs, out},
   ex = Quiet@Check[NotebookImport[f, "Input" -> "HeldExpression"], {}];
   defs = Flatten@Cases[ex, HoldComplete[(Set | SetDelayed)[lhs_, rhs_]] :>
        Module[{h = Quiet@Check[ToString[Unevaluated[lhs] /. {s_Symbol[___] :> s}, InputForm], "?"]},
         {h <> "  :=  " <> StringTake[ToString[Unevaluated[rhs], InputForm], UpTo[90]]}], {1, Infinity}];
   out = FileNameJoin[{outDir, FileBaseName[f] <> ".defs.txt"}];
   Export[out, StringRiffle[DeleteDuplicatesBy[defs, First[StringSplit[#, "  :=  "]] &], "\n"], "Text"];
   Print[FileNameTake[f], ": ", Length[ex], " input cells, ", Length[defs], " definitions"]],
  {f, files}];
