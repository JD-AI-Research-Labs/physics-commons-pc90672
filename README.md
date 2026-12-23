# Poisson statistics below the Quantum Sun avalanche threshold

Proposed proof of the full statement (P) in [Physics Commons PC-90672](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90672), [Yue Ma's problem #5276](https://github.com/OpenRSI-Foundation/physics-commons/issues/5276). External expert review is pending.

For every fixed $0<\alpha<1/\sqrt2$ and every fixed finite bath with simple energies and no pair summing to zero, we obtain the unit-intensity Poisson limit at the center of the spectrum. This includes milestone 1 and also treats $1/2<\alpha<1/\sqrt2$, where the direct bound on the norm of the last interaction exceeds the local level-spacing scale exponentially. The model has independent uniform fields and coupling coefficients on $[-1/2,1/2]$. See [the theorem](proof.md) for all conventions and a direct corollary at other fixed energies.

The limit still holds almost surely for the conditional Laplace functional if the disorder on the first $\lfloor pn\rfloor$ spins is fixed and only the remaining variables are averaged, for each fixed $0<p<1$. This uses the same infinite disorder sequence for all system sizes.

The result concerns the limiting distribution of the point process. It gives no minimum-gap estimate, claim of convergence of all moments of the original counts, or conclusion at or above $1/\sqrt2$. It does not settle the existence of an avalanche transition or milestone 3.

## Reading the argument

1. [The main proof](proof.md) removes a positive fraction of the last spin couplings when counting levels at finitely many spectral endpoints. Independent fields control the two energy denominators on each interaction edge. A local central limit calculation and a count of dependent sign patterns then give the Laplace functional after a small fraction of old levels is removed.
2. [The separation lemma](separation.md) justifies that removal. It works simultaneously with the spectrum and its negative. Sorted transport provides sets of labels with controlled local density. Around a typical label we can vary a whole block of new couplings in a large complex disk while tracking an isolated cluster. A radial estimate prevents the cluster variance from shrinking indefinitely along an eventually fixed number of descendants.

## Relation to previous work

- [Wojciech De Roeck and Amirali Hannani, arXiv:2506.13511v2](https://arxiv.org/abs/2506.13511v2) introduced the precise formulation used here and proved the Poisson limit for sufficiently small coupling. Their cluster argument, analytic treatment of spectral width and treatment of dependent spin lists motivated the approach. Here the number of spins added together grows proportionally to the current system size. The loss from the radial analytic estimate is then summable along the sequence of sizes.
- [Qingyun Qian, submission #5564](https://github.com/OpenRSI-Foundation/physics-commons/issues/5564) tackles milestone 2, the localization question for eigenvectors. We use the weighted resolvent estimate from the [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/67d2a451d0462ef60d0b1074fd5d250bf53f28ae/problems/PC-090672-result/proof.md). Section 1 of the separation lemma reproduces its argument in our notation and integrates over the resolvent width to control sorted transport. The Poisson proof does not assume the localization conclusion.

## Reproduction

The result is analytic. The optional [finite checks](check.py) use the Python standard library. Run from this directory.

~~~sh
python3 -I -B check.py | diff -u results.txt -
~~~

A successful comparison is silent. The [recorded output](results.txt) covers an exact two-level transport example, the determinants of field pairs for five fresh spins and the sign-plane count through ambient dimension five. These checks do not certify the limiting argument.

[Research log](log.md)

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating Codex agents selected the problem, developed and checked the argument, reviewed sources and prepared the files. No independent human verification is claimed.
