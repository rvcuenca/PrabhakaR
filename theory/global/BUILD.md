# Build the cumulative manuscript

Run from the directory containing master.tex. Use pdfLaTeX with mathpazo, Palatino mappings, Courier, AMS, geometry, microtype, booktabs, fancyhdr, titlesec, enumitem, hyperref and cleveref. The bibliography and cross-references are internal to these files. The master is independent of the package build.

    pdflatex -interaction=nonstopmode -halt-on-error master.tex
    pdflatex -interaction=nonstopmode -halt-on-error master.tex
    pdflatex -interaction=nonstopmode -halt-on-error master.tex

On a minimal TeX installation with the Pazo fonts present but their map disabled, replace master.tex on the command line by the following quoted input in Bash.

    '\pdfmapfile{+pazo.map}\input{master.tex}'

Check the final log, inspect every PDF page and recheck the argument after any change. The acceptance plan, source reconciliation, matrix, cumulative register and development report are in 9005 and the inherited 9004 records. See the verification archive for the frozen PDF, programs, inputs, proofs and external verification.
