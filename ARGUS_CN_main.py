import sys
import argparse
import pandas as pd
from utils.core_function import ARGUS_CN

def build_single_sample_df(args) -> pd.DataFrame:
    row ={"sample_id": args.sample_id,
            "segment_file": args.segment_file,
            "ploidy": args.ploidy,
            "sex": args.sex,
            "caller": args.caller}
    
    if args.caller == "cnvkit":
        row["purity"] = args.purity
    
    return pd.DataFrame([row])

def main():
    
    parser = argparse.ArgumentParser()
    
    # caller
    parser.add_argument("--caller",type=str, required=True, choices=["sequenza", "cnvkit"], help="CN caller used to generate segments")
    
    # metadata mode
    parser.add_argument("--metadata", type=str, help="Metadata file containing sample_id, segment_file, ploidy, sex")

    # single-sample mode
    parser.add_argument("--sample_id", type=str, help="sample ID")
    parser.add_argument("--segment_file", type=str, help="Sequenza Caller tab seperated file contians columns \
                                                            'chromosome', 'start.pos', 'end.pos', 'CNt', 'A', and 'B' or \
                                                            \nCnvkit Caller tab seperated file contians columns \
                                                            'chromosome', 'start', 'end', and 'log2'")
    parser.add_argument("--ploidy", type=float, help="CopyCaller ploidy value")
    parser.add_argument("--purity", type=float, help="Tumor purity (cnvkit only)")
    parser.add_argument("--sex", type=str, help="Male or Female")
    parser.add_argument("--outdir", type=str, default='.', help="outdir")
    
    args = parser.parse_args()
    

    # Argument validation logic
    if args.metadata:
        if any([args.sample_id, args.segment_file, args.ploidy, args.sex, args.purity]):
            parser.error("--metadata cannot be used with single-sample arguments")

        metadata_df = pd.read_csv(args.metadata, sep="\t")
        metadata_df["caller"] = args.caller

    else:
        # caller-specific required args
        required = {
            "--sample_id": args.sample_id,
            "--segment_file": args.segment_file,
            "--ploidy": args.ploidy,
            "--sex": args.sex,}
        
        if args.caller == "cnvkit":
            required["--purity"] = args.purity
            
        missing = [k for k, v in required.items() if v is None]

        if missing:
               parser.error(
                   f"Missing required arguments for caller '{args.caller}': "
                   f"{', '.join(missing)}"
               )

        metadata_df = build_single_sample_df(args)
    print (metadata_df)

    try:
        Long_RngR(metadata_df=metadata_df,
                  outdir=args.outdir)
    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
