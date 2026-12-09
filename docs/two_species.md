---
title: "What the two species of the dark spinor are"
subtitle: "A note in answer to the author's question of 2026-12-09"
date: "2026-12-09"
---

# 1. The question and the short answer

[Def] The author asked what the phrase *two species of the dark spinor* means exactly. In particular, he asked whether the
two species are made by applying the creation operator of the dark spinor twice to the vacuum.

[Def] **Short answer: no.** The two species are two different quantum fields, $\mho_1(x)$ and $\mho_2(x)$. Each one is a
massive four-component Dirac field. Each has its own creation and annihilation operators, and the two sets are
independent of each other. The two fields transform in the same way under the Lorentz group. They differ in one way
only: their charges under the gauge group $\mathrm U(1)_\zeta$ of the zeugon, which are $q_1=2$ for $\mho_1$ and $q_2=-1$
for $\mho_2$ [C:MA-ANOM]. A species is therefore a *kind of particle*, just as the electron and the muon are two kinds
of particle. It is not a *number of particles*. Applying the creation operator of one species twice gives a state of
two particles of that same species. It does not give the other species.

The rest of the note states this precisely and says where each statement comes from.

# 2. One species: the field and its operators

[Def] Fix a species $i\in\{1,2\}$. In the free theory (zeugon and contact term switched off), $\mho_i$ obeys the Dirac
equation $(i\gamma^\mu\partial_\mu-m_\mho)\mho_i=0$, with the Dirac matrices of the chiral basis of the model document,
docs/stage2_model.md, Section 2. Its expansion in plane waves is
$$\mho_i(x)=\int\!\frac{d^3p}{(2\pi)^3\,2E_p}\sum_{s=\pm\frac12}\Big[\hat c_i(\mathbf p,s)\,u(\mathbf p,s)\,e^{-ip\cdot x}
+\hat d_i^{\,\dagger}(\mathbf p,s)\,v(\mathbf p,s)\,e^{+ip\cdot x}\Big],\qquad E_p=\sqrt{\mathbf p^2+m_\mho^2}.$$
[Def] Here $u$ and $v$ are the usual spinor solutions of positive and negative energy, $s$ is the spin label,
$\hat c_i^{\,\dagger}(\mathbf p,s)$ creates a *particle* of species $i$, and $\hat d_i^{\,\dagger}(\mathbf p,s)$ creates its
*antiparticle*. The operators of one species obey the canonical anticommutation relations
$$\{\hat c_i(\mathbf p,s),\hat c_i^{\,\dagger}(\mathbf p',s')\}=\{\hat d_i(\mathbf p,s),\hat d_i^{\,\dagger}(\mathbf p',s')\}
=(2\pi)^3\,2E_p\,\delta^3(\mathbf p-\mathbf p')\,\delta_{ss'},$$
[Def] and every other anticommutator among them equals 0. The vacuum $\lvert0\rangle$ is the state that every
annihilation operator sends to 0. The masses of the two species are taken equal, $m_\mho$, as an assumption [A:AS-EQMASS].

[Def] **Applying a creation operator twice.** The state
$\hat c_1^{\,\dagger}(\mathbf p,s)\,\hat c_1^{\,\dagger}(\mathbf p',s')\lvert0\rangle$ holds *two particles of species 1*.
Its zeugon charge is $2q_1=4$. It changes sign when the two labels $(\mathbf p,s)$ and $(\mathbf p',s')$ are exchanged,
and it equals 0 when the labels coincide (the Pauli principle). Repeating the creation operator of species 1 never
produces a particle of species 2, because the operators of species 1 do not change the number of species-2 particles.

# 3. Two species: two independent fields

[Def] The model has two such fields, $\mho_1$ and $\mho_2$ (docs/stage2_model.md, Section 2, paragraph
*Species*). The operators of different species anticommute:
$$\{\hat c_1,\hat c_2^{\,\dagger}\}=\{\hat c_1,\hat c_2\}=\{\hat d_1,\hat d_2^{\,\dagger}\}=\{\hat c_1,\hat d_2\}=\dots=0$$
[Def] for all momentum and spin labels. Equivalently, at equal times
$\{\mho_{1}(t,\mathbf x)_A,\mho_{2}(t,\mathbf y)^\dagger_B\}$ equals 0, while
$\{\mho_{i}(t,\mathbf x)_A,\mho_{i}(t,\mathbf y)^\dagger_B\}=\delta_{AB}\,\delta^3(\mathbf x-\mathbf y)$ for each $i$, where $A,B$ are spinor
indices. Every state of the free theory is a sum of products of creation operators of the two species applied to
the one vacuum. The number of particles of species 1, the number of its antiparticles, and the same two numbers for
species 2 are four separate labels of a state. In the free theory each of the four is conserved, and none of them can
be changed by operators of the other species.

[Def] **What the label $i$ is.** The label $i$ is a *flavour* label, like the labels electron and muon. It is not
spin, and it is not the number of particles. One can collect the two fields into one column $(\mho_1,\mho_2)$, but the
two members carry different zeugon charges, so no symmetry of the model rotates one into the other. In particular they
do not form an isodoublet (the manuscript, Appendix A, under *Isodoublet*).

# 4. How the species are told apart

[Def] The two species differ only in the gauge charge:

| | $\mho_1$ | $\mho_2$ |
|:--|:--|:--|
| Lorentz transformation | Dirac spinor | Dirac spinor |
| bare mass | $m_\mho$ | $m_\mho$ |
| zeugon charge of the particle | $q_1=2$ | $q_2=-1$ |
| zeugon charge of the antiparticle | $-2$ | $+1$ |
| Standard Model charges | none | none |

[C:MA-ANOM] The charges are those of the model, which the anomaly check uses [C:MA-ANOM]. The absence of Standard Model
charges is an assumption of the model [A:AS-NOSM]. Because the charges differ, the species can be distinguished by
measuring the zeugon charge. A particle of species 1 cannot be the antiparticle of species 2: their charges, $2$ and
$+1$, differ.

# 5. Why the model has two species

[C:MA-SINGLE] A single Dirac field with a single gauge $\mathrm U(1)$ cannot meet three requirements at once: no gauge
anomaly; attraction, by its own gauge boson, of the Lorentz-scalar pair; and a pair of nonzero charge, which the Higgs
mechanism of the zeugon needs [C:MA-SINGLE]. With two species of charges $2$ and $-1$ all three hold. The anomalies
cancel [C:MA-ANOM]. Zeugon exchange attracts the pair made of one particle of each species, with charge factor
$-q_1q_2=2$ [C:MA-SAMESP]. The pair has charge $q_1+q_2=1$. The contact term of the model is the product
$G_{\rm 4f}J_1\cdot J_2$ of one current of each species [A:AS-NOSAME].

[Def] **The pair is made of one particle of each species.** The condensate of the model is the expectation value of
$\mho_1^{\mathsf T}\mathsf{Sing}\,\mho_2$, one field of species 1 and one of species 2. In operator language it is a
coherent superposition of pairs $\hat c_1^{\,\dagger}\hat c_2^{\,\dagger}$ with total spin 0 and opposite momenta. A pair
$\hat c_1^{\,\dagger}\hat c_1^{\,\dagger}$ of one species is a different channel. The model's ladder computation, with
the charge factor $-4$ for that channel, finds it repulsive under zeugon exchange [C:MA-SAMESP].

# 6. Summary

[Def] "Two species of the dark spinor" means two distinct Dirac fields, $\mho_1$ and $\mho_2$, with the same
Lorentz behaviour and the same bare mass but zeugon charges $2$ and $-1$. Each field has its own particle and
antiparticle operators, and the two sets anticommute with each other. Applying a creation operator twice makes two
particles of one species, never a particle of the other species. The model postulates the second species because a
single field cannot give an anomaly-free, attractive and charged condensate.
