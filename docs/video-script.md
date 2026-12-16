# Coral-QD video script (about 2:45)

This video has not been recorded yet. The optional hackathon submission item accepts a public or unlisted YouTube link lasting 2 to 3 minutes, and this script gives the screen sequence and spoken narration to record.

## 0:00 to 0:35: The problem and Tab 1 (QC)

**On screen:** Open the Coral-QD workbench at `http://127.0.0.1:8765` on Tab 1 (**QC**), filter to `QUARANTINE` and `FAIL`, and point to the wire warning rows.

**Narration:** A FusionScope puts two microscopes in one chamber: a fast SEM with backscatter and EDS channels, and a slow nanoscale AFM. Their pictures do not line up, bad files must be stopped, and operators need a ranked list for the slow scan. On Tab 1, **QC**, Coral-QD reads 111 channels from four JSON layouts across brass, polymer on silicon, and Nb3Sn wire: 66 pass, 32 warn, 10 are quarantined, and 3 fail. Polymer FIRE stiffness, adhesion, and error are quarantined because deflection sensitivity is stored as `Calibrated: false`, while FIRE topography stays usable. Empty brass files, a half-empty wire frame, and a mislabelled 60 micrometre AFM duplicate are also caught.

## 0:35 to 1:15: Tab 2 (Registration) and Tab 3 (Height)

**On screen:** Click Tab 2 (**Registration**) and show the brass, wire, and polymer 15 kV rows. Then click Tab 3 (**Height**) to show the RMSE table, verdict table, `height_rmse.png`, and surface table.

**Narration:** Tab 2, **Registration**, aligns the images from stage coordinates with uncertainty in nanometres. Brass AFM shifts by plus 10.8 and minus 6.3 micrometres with 279 nanometres uncertainty, raising correlation from minus 0.18 to 0.91, while the vendor-aligned AFM still differs by 2.6 micrometres. The wire AFM, EDS, and SE loop closes within 173 nanometres, and the polymer 15 kV SE frame stays unregistered at correlation 0.05. On Tab 3, **Height**, we test our comparative BSD height map on spatial blocks with the plane removed. On brass, it reaches 13.4 nanometres RMSE and correlation 0.82 with 15 nanometres median uncertainty, compared with 14.6 nanometres and 0.80 for the vendor gain-calibrated map, and is usable for relative relief. On polymer, both our map and the vendor map give 10.0 nanometres RMSE and correlation 0.50, with 10 nanometres median uncertainty, marked partial for large features only. Heights stay comparative, not certified.

## 1:15 to 2:00: Tab 4 (Next scan)

**On screen:** Click Tab 4 (**Next scan**), show `"Cu-rich high relief"` in the query box, pause on the matching features, and scroll to the top ranked `20 x 20 um` tiles.

**Narration:** Tab 4, **Next scan**, pairs EDS chemistry with image contrast to rank the next slow `20 x 20 um` AFM scan. On brass, Cu and Zn K lines support two phases with Cu over Cu-plus-Zn net-count ratios of 0.72 and 0.65, not weight percentages, plus a low-count inclusion. On polymer, both polymers are hydrocarbons on silicon, so EDS stays a silicon substrate signal with correlation minus 0.08 against the BSD domains; those domains are topographic. On wire, EDS identifies Nb3Sn filaments, a copper matrix, and a tantalum barrier overlapping silicon at 1.74 keV. Even without BSD on wire, the planner ranks `20 x 20 um` tiles, and `"Cu-rich high relief"` filters features with deterministic rules and no language model.

## 2:00 to 2:45: Tab 5 (Stats), documentation, and limits

**On screen:** Click Tab 5 (**Stats**) to show repeatability, Gage R&R, and the factorial table, then display `open_in_jmp.jsl` and `docs/SOP-MET-001.md`.

**Narration:** Tab 5, **Stats**, holds an extra metrology layer beyond the challenge criteria. Brass AFM trace versus retrace gives 12.01 nanometres RMSE and a 5.22 nanometre median difference. Crossed Gage R&R across four height methods gives 34.9 percent GRR and an NDC of 3.78, showing the methods do not agree closely. We also include a `2^3` factorial check, `open_in_jmp.jsl` for JMP, and `docs/SOP-MET-001.md`. Together, the final output gives an engineer a checked workflow that stops bad files, measures alignment and repeatability, tests height models honestly, and ranks the next slow scan. Every limit stays clear: heights are comparative, registration is not certified, the 50 nanometre Cpk limit is a reporting choice, and no 1550 nanometre optical loss is invented.
