#!/bin/bash

#python pyLong-RngR_main.py --caller sequenza --sample_id 13-099K1_LN --segment_file ../SEQUENZA_OUTFILES/SEGMENT_FILES/13-099K1_LN_segments.txt --ploidy 1.9 --sex M --outdir OUTDIR 

#python pyLong-RngR_main.py --caller cnvkit --sample_id LAPC4CR --segment_file /scratch/g/ndesarkar/HIGH_TMB_PROJECT/SU2C_UWTAN/TOOL-long-RngR/Haffner_Cellline_data/cnvkit/LAPC4CR/LAPC4CR_hg38_recal.cns --ploidy 2 --sex Female --purity 1 --outdir OUTDIR

python pyLong-RngR_main.py --caller sequenza --metadata Metadata_sequenza.tsv --outdir OUTDIR
