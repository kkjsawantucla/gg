Related work and positioning
============================

GG's configuration-space network combines ideas from several established lines of work. This page
states what is borrowed and what is a GG-specific engineering choice; it makes no novelty claims.
Bibliographic details should be re-checked against the publications before citing.

Graph transformation for chemistry — MØD
   Andersen, Flamm, Merkle and Stadler formalise chemical reactions as double-pushout (DPO) graph
   rewriting rules and explore reaction spaces with *strategies* that compose rule applications
   (e.g. J. L. Andersen et al., ICGT 2016, LNCS 9761). GG's composition operators (sequence, choice,
   repeat, ...) play a similar organisational role, but GG rules rewrite 3D periodic geometry and
   recompute connectivity; GG does not implement DPO semantics.

Periodic graphs and crystal nets
   Labelled quotient graphs, their derived covers and the gauge (shift) freedom of labels are
   standard in crystal-net theory (Chung, Hahn & Klee, Acta Cryst. A40, 1984; Delgado-Friedrichs &
   O'Keeffe, Acta Cryst. A59, 2003; Sunada, *Topological Crystallography*, 2013). GG uses these
   results directly; the combination with geometric tolerances and an atom-correspondence-sharing
   criterion for deduplication is a GG design choice.

Automated reaction-network exploration — Chemoton, YARP, RMG
   Chemoton (Simm & Reiher, J. Chem. Theory Comput. 13, 2017; Unsleber et al., 2022) explores
   molecular reaction networks with elementary-step searches and persistent databases; YARP (Zhao &
   Savoie, Nat. Comput. Sci. 1, 2021) enumerates graphical elementary reactions followed by
   transition-state searches; RMG (Gao, Allen, Green & West, Comput. Phys. Commun. 203, 2016)
   generates mechanisms from reaction families. These tools validate *reactions*; GG records
   *proposal relationships* between configurations of periodic surfaces and interfaces and leaves
   kinetics out of scope.

Energy-landscape networks — PATHSAMPLE, k-ART
   Discrete path sampling (Wales, Mol. Phys. 100, 2002; PATHSAMPLE) builds databases of minima and
   transition states for kinetics; the kinetic activation–relaxation technique (El-Mellouhi,
   Mousseau & Lewis, Phys. Rev. B 78, 2008) catalogues events by local topology. GG shares the idea
   of persistent, deduplicated minima databases and topology-indexed lookup, but its edges carry no
   barriers.

Grand-canonical global optimisation — GOCIA and GCBH
   GOCIA (Zhang and Alexandrova and co-workers) performs grand-canonical genetic-algorithm searches
   for clusters, interfaces and adsorbates; GG's own lineage is graph-based GCBH. GG 0.8 adds a
   shared network so that such searches and systematic grammar-driven enumeration contribute to one
   reusable memory, re-rankable at any chemical potential.

GG-specific extensions (engineering, not claimed as new science)
   Versioned, hashed rule definitions stored with every observed transformation; layered
   deduplication with an explicit uncertainty policy; graph differences that factor out wrapping
   exactly; exactness reporting for finite discrete models; budget- and resume-aware exploration.
