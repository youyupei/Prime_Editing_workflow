Final Oligo structure


These are the common elements in the oligo:

FWDprimer=AGCGTACACGTCTCACACC
Splitter=GTTTGGCAGCAGGTGGCATGCCACCTGCCCACGTGC
PolyT=TTTTTTT
BSMBIrev=GAATCGAGACG

Oligo construction:
${FWDprimer}$spacer${Splitter}$extension${PolyT}$barcode(12bp)$reporter(70bp)${BSMBIrev}$revprimer(20bp)
