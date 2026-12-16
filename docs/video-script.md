# Coral-QD video script (about 2:45)

Not recorded. The submission form asks for a public or unlisted YouTube link of 2 to 3 minutes. This is the script to record from.

**0:00 - 0:30. The metadata trap.**
Open the QC tab. Three samples, four JSON layouts, one schema. Point at the Polymer FIRE rows: status QUARANTINE, because the deflection sensitivity is stored Calibrated = false in two places. Point at the two empty Brass reconstructions and at the wire file labelled 60 um that is actually the 20 um scan.

**0:30 - 1:15. Registration and height.**
Show the brass AFM on the SEM. The stage coordinates are off by about +10.8 um in x and -6.3 um in y, and the uncertainty is a few hundred nanometres. The same inclusion, measured by hand as a centroid, agrees within 1.5 um. Then the height tab: vendor shape-from-shading versus AFM, and our two-parameter BSD model. Say plainly that ours is not reliable enough to replace either, and that the heights are comparative, not certified.

**1:15 - 2:00. Chemical versus topographic, and the next scan.**
Brass: two phases from the Cu and Zn lines, plus a low-count inclusion. The ratio is a net-count ratio, not a weight percent. Polymer: the domains are in the BSD image and not in the EDS, because both polymers are hydrocarbon on silicon. Wire: Nb3Sn filaments, copper matrix, Ta barrier, and no four-quadrant BSD, and the planner still ranks a 20 by 20 um tile. Type "Cu-rich high relief" in the query box.

**2:00 - 2:45. Repeatability and the paper trail.**
Trace against retrace on brass is about 12 nm RMSE. The Gage chart: %GRR and NDC, and the note that the methods do not agree tightly. Open `open_in_jmp.jsl` and `docs/SOP-MET-001.md`. Close on the limit: no certified registration, no certified height, no invented optical-loss number. This dataset is SEM, BSD, EDS and AFM.
