# Scoring Functions (`--scoring`)

| `--scoring` | Description | Source |
|---|---|---|
| `vina` | Standard Vina 1.2.7 scoring function | AutoDock Vina |
| `vinardo` | Vinardo as implemented in Vina 1.2.7 | AutoDock Vina |
| `ad4` | AutoDock 4.2 on AutoGrid4 maps (`--maps`) | AutoDock Vina |
| `vinardo_smina` | smina's Vinardo implementation | smina |
| `mvina` | Vina with mvina's re-fitted weights | mvina |
| `dkoes_scoring`, `dkoes_fast` | smina's built-in scoring functions | smina |
| `glycotorch` | Vina + GlycoTorch-Vina GAG linkage CHI energy | GlycoTorch-Vina |
| `vina_carb` | Vina + Vina-Carb glycosidic CHI energy | Vina-Carb |
| `vina_xbsh` | Vina + halogen bond (XBSF) and sulfur σ-hole | vinaXB + vinaSH |
| `vina_xb` | Vina + halogen-bond terms alone | vinaXB |
| `vinaSH` | Vina + sulfur σ-hole term alone | vinaSH |
| `lin_f9` | Lin_F9 (9 linear terms, 2 mid-range Gauss terms; rejects metalloproteins) | Lin_F9 |

!!! warning "AutoDock4 (`ad4`) receptor preparation"
    `--scoring ad4` requires AutoGrid 4.2.7 maps (`--maps`) and a **charged** receptor (prepare with Meeko; Open Babel's `-xr -p 7.4` writes zero charges).

## Units & Parity

- All energies are reported in **kcal/mol** and all distances/box sizes (`--size_*`) in **Å**.
- Every native `search × scoring` pair is parity-checked against its upstream oracle; cross-combinations (e.g., `--search gwo --scoring vinardo`) run cleanly as experimental configurations.
