# Coral-QD video script (about 2:45)

This video has not been recorded yet. This script gives a 2 to 3 minute screen sequence and spoken narration.

## 0:00 to 0:40: The problem and brass

**On screen:** Open the Coral-QD workbench at `http://127.0.0.1:8765` with Brass selected. Point to the SEM frame, the AFM height, the reconstructed height, and the EDS map, then to the registration shift, height error, and uncertainty beside them.

**Narration:** A FusionScope puts two microscopes in one chamber: a fast SEM with backscatter and EDS channels, and a slow nanoscale AFM. Their pictures do not line up, bad files must be stopped, and operators need a ranked list for the slow scan. The workbench shows one sample at a time. On brass, the SEM frame, the AFM height, the annular BSD height, and the Cu EDS map are on one page. AFM trace shifts by plus 10.84 and minus 6.28 micrometres, with 387 nanometres combined uncertainty, and correlation rises from minus 0.18 to 0.91. The comparative BSD height reaches 13.4 nanometres RMSE and correlation 0.82 with 15 nanometres median uncertainty, against 14.6 nanometres and 0.80 for the vendor map. Heights stay comparative measurements.

## 0:40 to 1:20: Polymer and the unregistered 15 kV frame

**On screen:** Select Polymer. Point to the 7.5 kV SEM frame, the AFM height, the reconstructed height, and the Si EDS map. Then point to the unregistered 15 kV row under the pictures.

**Narration:** On polymer, the 22 micrometre AFM aligns onto the 40 micrometre SEM frame with a combined uncertainty of 172 nanometres and correlation 0.56. Both the annular BSD height and the vendor gain-calibrated map give 10.0 nanometres RMSE and correlation 0.50. The stored-scale raw vendor map gives 9.6 nanometres RMSE and correlation 0.50, with 10 nanometres median uncertainty, marked partial for large features only. The 15 kV SE frame stays unregistered against the 7.5 kV frame at correlation 0.05, below the 0.20 cutoff. The silicon correlation with the bright BSD domains is minus 0.08. Those feature rows list BSD contrast. The polymer EDS class rows keep the measured C and Si lines.

## 1:20 to 2:00: Wire, QC failures, and ranked tiles

**On screen:** Select Wire. Point to the SEM frame, the AFM height, and the EDS map, then to the reconstructed-height panel, which states that wire has no four-quadrant BSD. Scroll to the QC failure table, the ranked features, and the ranked `20 x 20 um` tiles.

**Narration:** Wire has no four-quadrant BSD. The page shows the nested 20 micrometre AFM, the 60 micrometre SE frame, and the Nb EDS map. The AFM, EDS, and SE loop closes within 173 nanometres, which is smaller than the 276 nanometre combined uncertainty. QC failures stay in a short table: two empty brass files and the half-empty wire frame `r00_sem_se`. Every detected feature is ranked inside its scene, and the top `20 x 20 um` tiles are ranked under the pictures. On brass, Cu and Zn K lines support two phases with Cu over Cu-plus-Zn net-count ratios of 0.72 and 0.65. Those ratios are relative net counts. On wire, EDS identifies Nb3Sn filaments, a copper matrix, and a tantalum barrier overlapping silicon at 1.74 keV. The copper-rich high-relief query stays a deterministic filter with no language model.

## 2:00 to 2:45: Gage, documentation, and limits

**On screen:** Stay on the workbench and point to the recorded-numbers line, then show `open_in_jmp.jsl` and `docs/SOP-MET-001.md`.

**Narration:** Coral-QD reads 111 channels from four JSON layouts: 66 pass, 32 warn, 10 are quarantined, and 3 fail. Polymer FIRE stiffness, adhesion, and error are quarantined because deflection sensitivity is stored as `Calibrated: false`, while FIRE topography stays usable. Brass AFM trace versus retrace gives 12.01 nanometres RMSE and a 5.22 nanometre median difference. Crossed Gage R&R across four height methods gives 25.5 percent GRR and an NDC of 5.35. That is moderate disagreement, so the methods should not be treated as interchangeable. The `2^3` factorial check, `open_in_jmp.jsl` for JMP, and `docs/SOP-MET-001.md` stay with the workflow. Heights are comparative measurements, registration is a measured shift with a stated uncertainty, and the 50 nanometre Cpk limit is a reporting choice.
