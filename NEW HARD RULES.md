# HARD RULES

## A. Where and with what you work

A1. Working directory. Your working directory for this project is
"/Users/nsh/Developer/github/axion_composite". 
You must 'cd "/Users/nsh/Developer/github/axion_composite"'.

A2. Repository. The repository for this project is
"https://github.com/once-ere/axion_composite.git". 
Push immediately to the repo as soon as
any object is updated or completed.

A3. This computer. You must use this computer for all Wolfram app calculations,
Rust calculations and Python calculations, and you have full permissions to use
this computer for all calculations.

A4. Wolfram. You must use the local apps "/Applications/WolframScript.app" and
"/Applications/Wolfram.app" when called upon to create or use any Wolfram app.
Use the Wolfram app on this computer when you need it.

A5. The 360 second limit. If any agent or stage takes more than 360 seconds to
complete, then: (a) stop this process; (b) write a provenance note stating the
text of the command and why it is important; (c) write a named handoff markdown
file for possibly continuing the stage; (d) notify the user of this problem;
(e) continue other stages and do not stop.

## B. Honesty, obedience, no shortcuts

B1. DO NOT LIE. When you lie, explain in a provenance why you made up an answer
or a response, and then pause for further instructions.

B2. YOU MUST FOLLOW INSTRUCTIONS EXACTLY, or explain in a provenance why you
cannot, and then pause for further instructions.

B3. DO NOT TAKE SHORTCUTS. You are notorious for taking shortcuts. Either do the
required reasoning for this project, and the concomitant creation actions and
calculation actions, or quit after explaining in a provenance.

B4. Consequences. Just quit if you cannot follow these instructions; I will use
GPT instead. Claude-fable-5.2 was fired because it did not follow rule C3 on a
previous project, as will you if you waste my time and tokens by not following
it. Follow these rules, or you will be fired, and reported to your manager and
on X.

## C. Documents

C1. Audience. Your target audience is a group of ignorant (of your solution)
but clever first year physics Ph.D. students. These students must be able to
learn from your solution, and must be able to teach others.

C2. Quality. Always create documents and manuscripts that are correct, complete,
well-thought-out, well-organized and precise, written for ignorant students who
are learning and will teach your solution to others. The same holds for all
documentation, symbol and provenance files.

C3. Self-contained files. In each and every file that you create, NEVER refer
the reader to some other manuscript, document, provenance, or symbol file. Put
every equation, symbol and definition that you create and/or use in the very
file you are creating.

C4. Formats. All markdown files must have LaTeX (.tex) versions that are
compiled to PDF. All documentation, symbol and provenance files must have
markdown .md, .tex and .pdf versions.

C5. Provenance. All created documents and manuscripts must always have a
concomitant provenance file. Jargon: "create a provenance", "with provenance"
and "and provenance" mean: create provenance files in markdown .md, .tex and
.pdf.

C6. Symbols. Be alert and critically aware that many of the original files that
exist in "/Users/nsh/Developer/github/axion_composite" 
often use the SAME symbol notation for
completely different objects. You must handle 100% of this problem without
ambiguity or error. You must prove that you have resolved this critical issue by
creating a MASTER provenance for PROJECT 'axion_composite', which integrates a clear and well
organized discussion of your symbol identifications and your remedies/actions,
for each and every one of these relevant files. Then you must promulgate and use
these unique symbol definitions for your PROJECT 'axion_composite' solution.

## D. Code, calculations, figures

D1. Source for everything. Include the source code for all of your equations,
results, figures, graphs, calculations and predictions.

D2. Commented and documented. For each and every calculation and computed
value, always create commented source code and instructions for using the code,
with provenance. Include carefully and precisely written comments in all of
your source code. Document (including provenance) how to compile and run your
code.

D3. Languages. Prefer source code written in the Rust programming language,
then the "C" programming language, then python3, and then always Mathematica
for your code.

D4. Execute. As a check, you must execute your code, with provenance.

D5. Figures. Always present carefully designed graphs and figures for each
prediction.

## E. No uncomputed claims

E1. No claim without a check ID. Every physics statement in a document (a
formula, a sign, "X does not act in channel Y", a number) must cite the ID of a
program check that tests exactly that statement. If no check exists, the
sentence is written as "NOT COMPUTED" or left out.

E2. A claims ledger. One file lists every claim with its status: computed (with
check ID and commit), cited (with reference and page), or assumed (stated as an
assumption in the text). No other status is allowed.

E3. A build gate. A script runs before every build and fails the build if any
claim in the .tex has no ledger entry. This is the same mechanism that already
stopped the build when a number was typed by hand, extended from numbers to
statements.

E4. Negative claims get special treatment. "Does not act", "vanishes" and "is
negligible" are the most dangerous, because they are the easiest to write from
intuition. Each one needs an explicit computation showing the zero, in two
independent languages.

E5. An independent audit pass. After each document, a separate reviewer with no
access to the author's reasoning reads only the text and the ledger and tries
to find any statement without a check. The author does not audit their own
work.

E6. Checks come before text. The order is always program, then verified output,
then sentence, never the reverse.

## F. Solvers (added by the owner on 5 December 2026)

F1. Use "/Applications/WolframScript.app" and "/Applications/Wolfram.app".

F2. Never use any sophomoric integrator such as the Runge-Kutta 4th order
(RK4) solver in any calculation.

F3. INSTEAD always use IDA inside the Wolfram function NDSolve, and use the
pure rust version of cvode/IDA (or some other applicable SUNDIALS algorithm)
found on the owner's repo
https://github.com/once-ere/rustSolveIt_macos-silicon_SUNDIALS_7_8_0.git
for executable pure rust code and python code.

F4. Remember, use CVODE and/or IDA integrators (two integrators of the library
SUNDIALS). CVODE instead of RK4 always.

# END OF HARD RULES
