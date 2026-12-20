# Literature check: nested shells in the icosahedral grid

For the planned Math Horizons article and video built on `hidden_klimax_in_the_grid.html`.
Checked 2026-12-20.

Labels used below:
- **[read]** means the source text (or its abstract) was read.
- **[cited]** means only the bibliographic record was confirmed, or the source was seen cited elsewhere.
- **[computed]** means it was checked numerically against the page's own construction.

## The construction being checked

- Project the 6D integer grid Z^6 into 3D using the standard icosahedral vectors (0,±1,φ), (±1,φ,0), (φ,0,±1).
- Keep the points whose hidden-direction ("perpendicular") part lies inside a ball of radius W.
- The page uses W = 1.45.
- Sort the kept points by distance from the center.

## Results [computed]

| Shell | Radius | Points | Solid |
|---|---|---|---|
| 1 | 1.000 | 12 | icosahedron |
| 2 | 1.701 | 30 | icosidodecahedron (Archimedean, not Platonic) |
| 3 | 2.384 | 20 | dodecahedron |
| 4 | 2.753 | 30 | icosidodecahedron |
| 5 | 2.929 | 60 | — |
| 6 | 3.236 | 72 | 12 + 60 mixed |

### The window

- The 12 / 30 / 20 nest holds only for windows between 1.0515 and 1.4511.
- The page's 1.45 is 0.001 below the upper edge. Above that edge, a 60-point shell at r = 1.973 enters between the icosidodecahedron and the dodecahedron.
- **Use W ≈ 1.25 for a safe margin.**

### Scaling by φ

- φ links only some shells: 84 shells out to r = 12 fall into 68 separate φ-families.
- φ³ maps every shell onto a shell of the same solid:

| Shell | × φ³ |
|---|---|
| icosahedron, 1 | 4.236 |
| icosidodecahedron, 1.701 | 7.207 |
| dodecahedron, 2.384 | 10.099 |

- There is **no shell at r = φ**, so the icosahedron has no φ partner.
- The φ-ladder shells are exactly the points whose six integer coordinates add to an even number. That set is the D6 sublattice (the "F-type" module).

## What is already established

**Orbit sizes (standard group theory).**
- Under full icosahedral symmetry, a shell is a union of orbits of size 1, 12, 20, 30, 60 or 120.
- So a shell can never be a tetrahedron, cube or octahedron. Only 2 of the 5 Platonic solids can appear as shells.
- The other three appear only as symmetry-breaking subsets:
  - a tetrahedron or cube inside the dodecahedron (Kepler's five cubes)
  - an octahedron inside the icosidodecahedron
- This matches the real Tsai cluster, whose inner tetrahedron is orientationally disordered.

**φ and φ³ self-similarity (inflation).**
- Z^6 projects to the "P-type" module. That module is closed under scaling by φ³, but not by φ.
- Its even-sum half (from D6, the "F-type" module) is closed under scaling by φ.
- Scaling by φ in real space shrinks perpendicular space by 1/φ, so a centered ball window keeps the scaled points. That is why the ladder never ends.
- Sources:
  - Katz & Duneau 1986, J. Physique 47, 181, doi:10.1051/jphys:01986004702018100 [cited]
  - Rokhsar, Mermin & Wright 1987, PRB 35, 5487, doi:10.1103/PhysRevB.35.5487 [cited]
  - Huck 2008, Z. Kristallogr. 223, 757, arXiv:0810.0407 [read]
  - Elser 1986, Acta Cryst. A42, 36, doi:10.1107/S0108767386099932 [cited]

**Hierarchical clusters with φ³ scaling.**
- Janot & de Boissieu 1994, "Quasicrystals as a hierarchy of clusters", PRL 72, 1674, doi:10.1103/PhysRevLett.72.1674 [cited]
- Quiquandon & Gratias 2014, C. R. Physique 15, 18, doi:10.1016/j.crhy.2013.09.008 [read in part]
  - Generic cluster: two triacontahedra in ratio φ, plus an icosidodecahedron.
  - Choosing which orbits are filled gives the Mackay, Bergman or Tsai cluster.

**Nested shells from projecting Z^6. This is the closest prior work; the article must cite it.**
- Koca, Koca & Koc, arXiv:1403.2847, section on B6 [read]
  - Squared norm 1 gives an icosahedron.
  - Squared norm 2 gives two icosidodecahedra in ratio φ.
- Thomas, Twarock, Valiunas & Zappa, "Nested Polytopes with Non-Crystallographic Symmetry Induced by Projection", Bridges 2015, 167–174 [read]
  - Classifies nested icosahedral shells from Z^6 orbits.
  - The application is viruses, not quasicrystals.
- Twarock, Valiunas & Zappa, Acta Cryst. A71 (2015), arXiv:1411.2115 [abstract read]
- Baez & Egan, "Icosidodecahedron from D6", AMS Visual Insight blog, 2015. An animated GIF of the φ-pair of icosidodecahedra. [read]

**Shells of a ball-windowed icosahedral set: our exact setup.**
- A. Weiss, "On shelling icosahedral quasicrystals", in Baake & Moody (eds.), *Directions in Mathematical Quasicrystals*, CRM Monograph Series 13, AMS 2000, 161–176. [cited, NOT READ]
- **Read this before claiming anything about the shell list is new.**
- Baake & Grimm, "A Note on Shelling", arXiv:math/0203025 [read]
  - Says central-shelling results exist only for ball windows.
  - Calls ball windows "slightly artificial". Expect a referee to raise this.
- Longuet-Higgins, "Nested triacontahedral shells, or how to grow a quasi-crystal", Math. Intelligencer 25(2), 2003, doi:10.1007/BF02984832 [cited]. Expository precedent; read and cite.

**Real clusters (materials science).**

| Cluster | Shells from the center | Source |
|---|---|---|
| Mackay | 12 icosahedron → 30 icosidodecahedron → 12 icosahedron | Mackay 1962, Acta Cryst. 15, 916; Elser & Henley 1985, PRL 55, 2883 [cited]; Lin & Corbett 2006, PNAS 103, 13589 [read] |
| Bergman | 12 → 20 → 12 → 60 | Bergman, Waugh & Pauling 1957, Acta Cryst. 10, 254 [cited] |
| Tsai | 4 (disordered) → 20 → 12 → 30 → 92 | Takakura et al. 2007, Nature Mater. 6, 58 [abstract read] |
| **This grid (W = 1.25–1.45)** | **12 → 30 → 20** | **matches none of them** |

- The first two shells (12 at r = 1, then 30 at r = 1.701) have exactly Mackay's geometry and radius ratio.
- The Mackay cluster's outer 12 at r = 2 is cut out by the window.

## What might be new

None of this is a new theorem. Ranked from most to least promising:

1. **The video.** No visualization was found that lights up projected Z^6 shells one at a time or shows the φ ladder inside the quasicrystal construction. (Inferred from searching. Worth a direct YouTube check.)
2. **The undergraduate write-up.** No MAA venue (Math Horizons, CMJ, Math Magazine, Monthly) was found doing the 6D → 3D icosahedral case. The research results exist but are scattered across crystallography, virology and blog posts.
3. **The explicit illustrated split:**
   - φ steps for the even-sum shells
   - φ³ steps for all shells
   - this explains why the icosahedron and dodecahedron skip φ

   It is implicit in the P/F module theory. No explicit statement of it was found, but Weiss 2000 is unchecked.
4. **The exact window interval (1.0515, 1.4511)** for the 12 / 30 / 20 nest. It is a small, concrete computation, unpublished as far as the search found.
5. **The torus identities: true but trivial.**
   - R/r = (φ^k + 1)/(φ^k − 1).
   - The map x ↦ (x+1)/(x−1) is its own inverse. It swaps φ ↔ φ³ and φ² ↔ √5, which is why k = 1 and k = 3 give φ³ and φ.
   - Best used as a closing puzzle, not a result.

## Fixes needed before writing

- **Title:** not "the Platonic solids". Only the icosahedron and dodecahedron appear; shell 2 is the Archimedean icosidodecahedron.
- **The page's line "it is the measured cluster structure of real quasicrystals" is wrong as stated.** The 12/30/20 order matches no measured cluster. The defensible version: the first two shells reproduce the inner Mackay cluster.
- **Window:** change W from 1.45 to about 1.25. Then say the nest depends on the window, and show the range.
- **φ ladder wording:** say it runs on the even-sum points (the icosidodecahedra), and that the whole nest repeats at φ³.

## Venue: Math Horizons

- Editor: Stuart Boersma, mathhorizons@maa.org.
- Length: 2,200 words or fewer, in LaTeX or Word.
- Submit via maa.tandfonline.com/journals/umho20.
- Pre-submission queries are welcome. Ask about figures, color and linking the video.
- Nearby past pieces:
  - Goodman-Strauss, "Aperiodic Discoveries" (2023)
  - Ehrenborg, "The icosahedron and the alternating group" (2026)
  - Brenton, "Plato, Poincaré, and the Enchanted Dodecahedron" (2013)

  These are titles only, not read.
- (These details come from search snippets; the publisher pages blocked direct fetch.)

## Still to read

- Weiss 2000 (needs a library copy).
- Koca et al. §B6 in full.
- Longuet-Higgins 2003.
- Baake & Grimm, *Aperiodic Order* vol. 1, §7.4.
