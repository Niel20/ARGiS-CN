import os
import sys
import pandas as pd
import matplotlib.pyplot as plt
from utils.chr_arm_cn_stats import getArmPerc
from utils.chr_cn_plot import chromosome_view, chromosome_arm_CN_stats_view, genome_view, filter_genome_view
from utils.classify_cn_event import classify_cn_event_autosomal, classify_cn_event_chrX, reformat_segment_df




# def Long_RngR(sample_name, segement_file, ploidy_value, sex, outdir):
def Long_RngR(metadata_df, outdir):
        
        dfs_segement_multi = []
        
        for i, row in metadata_df.iterrows():
                caller = row['caller']
                sample_name = row['sample_id']
                segment_file = row['segment_file']
                ploidy_value = row['ploidy']
                sex = row['sex']
                print (sample_name)
                
                if caller == 'sequenza':
                        df_segement = pd.read_csv(segment_file, sep='\t')
                        ### check the columns header and format ###
                        expected_headers = ['chromosome', 'start.pos', 'end.pos', 'CNt', 'A', 'B']
                        if not set(expected_headers).issubset(df_segement.columns):
                            print(f"Error: Expected columns {expected_headers}, but got {list(df_segement.columns)}")
                            sys.exit(1)
                        
                        if not all(col in df_segement.columns for col in expected_headers):
                            print("Error: Missing required columns")
                            sys.exit(1)
                
                if caller == 'cnvkit':
                        purity_value = row['purity']
                        df_segement = pd.read_csv(segment_file, sep='\t')
                        ### check the columns header and format ###
                        expected_headers = ['chromosome', 'start', 'end', 'log2']
                        if not set(expected_headers).issubset(df_segement.columns):
                            print(f"Error: Expected columns {expected_headers}, but got {list(df_segement.columns)}")
                            sys.exit(1)
                        
                        if not all(col in df_segement.columns for col in expected_headers):
                            print("Error: Missing required columns")
                            sys.exit(1)
                        
                        df_segement = reformat_segment_df(df_segement, purity=purity_value, ploidy=ploidy_value)
                            
                    
                if not df_segement['chromosome'].astype(str).str.contains('^chr', regex=True).all():
                    print(f"Error: Column 'chromosome' does not follow 'chr' format.")
                    sys.exit(1)
                chromosomes_to_keep = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY']  ## filter the chromosomes and keep chr1-23,X,Y
                df_segement = df_segement[df_segement['chromosome'].isin(chromosomes_to_keep)]
                ###########################################
                
                if sex.upper() == 'MALE' or sex.upper() == 'M':
                    df_x = df_segement.loc[df_segement['chromosome']=='chrX'].copy()
                    df_auto = df_segement.loc[df_segement['chromosome']!='chrX'].copy()
                    
                    df_x.loc[:, 'CN_status'] = df_x.apply(lambda row: classify_cn_event_chrX(row["CNt"],
                                                                                        row["A"],
                                                                                        row["B"],
                                                                                        round(ploidy_value)), axis=1)
                    df_auto.loc[:, 'CN_status'] = df_auto.apply(lambda row: classify_cn_event_autosomal(row["CNt"],
                                                                                                    row["A"],
                                                                                                    row["B"],
                                                                                                    round(ploidy_value)), axis=1)
                    df_segement = pd.concat([df_auto, df_x], ignore_index=True)
                    
                elif sex.upper() == 'FEMALE' or sex.upper() == 'F':
                    df_segement.loc[:, 'CN_status'] = df_segement.apply(lambda row: classify_cn_event_autosomal(row["CNt"],
                                                                                        row["A"],
                                                                                        row["B"],
                                                                                        round(ploidy_value)), axis=1)
                else:
                    print ('Error: Missing correct sex argument, Expected argument male, m, female, f')
                    sys.exit()
                    
                df_segement['Ploidy'] = ploidy_value
                df_segement['Sample_name'] = sample_name
                df_segement = df_segement[['Sample_name', 'chromosome', 'start.pos', 'end.pos', 'CNt', 'A', 'B', 'CN_status', 'Ploidy']]
                # print (df_segement)
                dfs_segement_multi.append(df_segement)
                
                df_chr_arm_cn_perc = getArmPerc(df_segement)
                # print (df_chr_arm_cn_perc)
                
                ## chromsome view figure
                fig1 = chromosome_view(df_segement)
                fig2 = chromosome_arm_CN_stats_view(df_chr_arm_cn_perc)
                fig3 = genome_view(df_segement)
                
                
                #### outfiles single samples mode ####
                os.makedirs(outdir, exist_ok=True)
                os.makedirs('%s/%s'%(outdir, sample_name), exist_ok=True)
                os.makedirs('%s/%s/plots'%(outdir, sample_name), exist_ok=True)
                df_segement.to_csv('%s/%s/%s_CN_status.tsv'%(outdir, sample_name, sample_name), sep='\t', index=False)
                df_chr_arm_cn_perc.to_csv('%s/%s/%s_ChrArm_CN_percent.tsv'%(outdir, sample_name, sample_name), sep='\t', index=False)
                
                fig1.tight_layout()
                fig1.savefig('%s/%s/plots/%s__chromosome_view.pdf'%(outdir, sample_name, sample_name), bbox_inches='tight', dpi=500)
                plt.close(fig1)
                
                fig2.tight_layout()
                fig2.savefig('%s/%s/plots/%s__chromosome_arm_CN_stats.pdf'%(outdir, sample_name, sample_name), bbox_inches='tight', dpi=500)
                plt.close(fig2)
                
                fig3.tight_layout()
                fig3.savefig('%s/%s/plots/%s__genome_view.pdf'%(outdir, sample_name, sample_name), bbox_inches='tight', dpi=500)
                plt.close(fig3)
                
                ##################
                
        ##### multi sample mode execution #####
        df_segement_multi = pd.concat(dfs_segement_multi)
        print (df_segement_multi)
        
        fig4 = filter_genome_view(df_segement_multi)
        
        
        fig4.tight_layout()
        fig4.savefig('%s/filter_CN_status_genome_view.pdf'%(outdir), bbox_inches='tight', dpi=500)
        plt.close(fig4)
        #######################################
                
                