# Terminology revision — 2026-10-14

Author-requested English terminology where translated method names were unclear. Entire current main.tex reread. Equation blocks unchanged; numerical data, roots and acceptance criteria unchanged. Source: lattice_sums.py finite loops m=1,...,M, containing paired positive/negative reciprocal indices and analytic acceleration terms. Nlat200 is a series truncation index, not 200physicalimages and not BEM M24. H20 is highest harmonic-pair index, maxorder40.

Replaced unclear reticular wording with lattice sums / accelerated series / truncation index; introduced harmonic expansion/order/truncation, boundary element method(BEM), bound state in the continuum(BIC), double-layer potential/jump relation, singular value decomposition(SVD), row scaling, probe matrix, singular-value gap, graded Gauss quadrature, method of fundamental solutions(MFS), collocation points, branch tracking/vector overlap, real-band screening, off-grid BIE residual and density oversampling. Standard unambiguous mathematical Spanish remains (eigenvalues, parity, norms, integrals, normal derivative). Removed literal 'blancos' for field targets; explicitly says evaluationpointsdistinctfromBEMnodes. Corrected phasecaptiongender.

No new scientific interpretation or manufactured terminology validation. Names are linked to formula/implementation meanings, rather than imposed as unexplained translations.

Verification: full-project pdflatex -draftmode passes (no replacement PDF generated). Built-in single-document compiler fails because it cannot resolve external figures/geometry.pdf; relative project paths retained for Overleaf. Existing compiled PDF is not regenerated in this terminology-only editor task.
