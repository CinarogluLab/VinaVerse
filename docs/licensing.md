# Licensing & Citation

## Licensing

`core/` is a modified AutoDock Vina 1.2.7 codebase released under the **Apache License 2.0** (`core/LICENSE`, `core/NOTICE`). No upstream code is copied into `core/`; every port is implemented cleanly against VinaVerse's Vina 1.2.7 API.

Upstream oracle programs in `engines/` are pinned git submodules (or SHA-256-pinned tarballs/binaries fetched only at oracle build time) and retain their own licenses:

- **Apache-2.0:** AutoDock Vina, QuickVina / QuickVina-W, idock, Vina-ACO, vinaXB, vinaSH, Vina-Carb, GlycoTorch-Vina.
- **GPL-2.0 / GPL-3.0:** smina (GPL-2.0), Lin_F9 (GPL-3.0 oracle binary).
- **CBBio Open-Source License (non-commercial):** PSOVina, PSOVina2LS, GWOVina, FireflyVina2LS.
- **No license stated:** RDPSOVina, MPSOVina, EMPSOVina, FWAVina, AutoDock Koto, mvina.

## Citing

Please cite **the original paper of each method you use** (listed with DOIs in `engines.yaml`) alongside AutoDock Vina:

- O. Trott, A. J. Olson. AutoDock Vina: improving the speed and accuracy of docking with a new scoring function, efficient optimization, and multithreading. *J. Comput. Chem.* **31**, 455–461 (2010).
- J. Eberhardt, D. Santos-Martins, A. F. Tillack, S. Forli. AutoDock Vina 1.2.0: New docking methods, expanded force field, and Python bindings. *J. Chem. Inf. Model.* **61**, 3891–3898 (2021).
