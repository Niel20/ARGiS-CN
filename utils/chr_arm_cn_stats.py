import os
import sys
import pandas as pd

def calc_perc(df, chr_arm):
    categories = ['biallelic_loss', 'mono_loss', 'neutral', 'gain', 'amplification', 'hyperamplification']
    df['length'] = df['end.pos'].astype(int) - df['start.pos'].astype(int)
    df = df[['chromosome', 'CN_status', 'length']]
    grouped_cn_event = df.groupby(['chromosome', 'CN_status'])['length'].sum()
    df_perc = (grouped_cn_event / grouped_cn_event.groupby('chromosome').transform('sum')) * 100
    df_perc = df_perc.reset_index().set_index('CN_status')
    df_perc = (df_perc['length']
                .round(2)
                .reindex(categories, fill_value=0)
                .to_frame(name=chr_arm)
                .T
                .reset_index()
                .rename(columns={'index':'chr_arm'}))
    return df_perc


def cal_centromeres():
    df_cyto = pd.read_csv("/scratch/g/ndesarkar/Divin_works/REFERENCE_FILES/CHROMOSOME_CYTOBANDS/cytoBand.txt", sep="\t",
                   names=["chrom", "start", "end", "band", "stain"])
    
    df_cyto_cen = df_cyto.loc[df_cyto['stain'].str.contains('cen')]
    
    centromere_dict = {}
    for chrom, grp in df_cyto_cen.groupby('chrom', sort=False):
        cen_pos = (grp['start'].min()) + (grp['end'].max() - grp['start'].min())/2
        centromere_dict[chrom] = cen_pos
    return centromere_dict


def getArmPerc(df):
    ## centromeres info
    centromeres = cal_centromeres()
    
    dfs_chr_arm = []
    for chr_, df_chr in df.groupby('chromosome', sort=False):
        df_chr = df_chr.reset_index(drop=True)
        centromere_pos = centromeres[chr_]
        sample_name = df_chr['Sample_name'][0]
        
        df_p = df_chr.loc[df_chr['end.pos'] <= centromere_pos].reset_index(drop=True)  ## chr p arm df
        df_q = df_chr.loc[df_chr['start.pos'] > centromere_pos].reset_index(drop=True) ## chr q arm df
        
        if not df_p.empty:
            chr_arm = '%s_p'%(chr_)
            df_p_perc = calc_perc(df_p, chr_arm)
            df_p_perc['Sample_name'] = sample_name
            df_p_perc = df_p_perc[['Sample_name'] + [col for col in df_p_perc.columns if 'Sample_name' not in col]]
            dfs_chr_arm.append(df_p_perc)
        
        if not df_q.empty:
            chr_arm = '%s_q'%(chr_)
            df_q_perc = calc_perc(df_q, chr_arm)
            df_q_perc['Sample_name'] = sample_name
            df_q_perc = df_q_perc[['Sample_name'] + [col for col in df_q_perc.columns if 'Sample_name' not in col]]
            dfs_chr_arm.append(df_q_perc)
    
    df_chr_arm = pd.concat(dfs_chr_arm)
    df_chr_arm = df_chr_arm.reset_index(drop=True)
    return df_chr_arm


def getArmPerc_forplot(df):
    ## centromeres info
    centromeres = cal_centromeres()
    
    dfs_chr_arm = []
    for chr_, df_chr in df.groupby('chromosome', sort=False):
        df_chr = df_chr.reset_index(drop=True)
        centromere_pos = centromeres[chr_]
        sample_name = df_chr['Sample_name'][0]
        
        df_p = df_chr.loc[df_chr['end.pos'] <= centromere_pos].reset_index(drop=True)  ## chr p arm df
        df_q = df_chr.loc[df_chr['start.pos'] > centromere_pos].reset_index(drop=True) ## chr q arm df
        
        if not df_p.empty:
            chr_arm = '%s_p'%(chr_)
            df_p_perc = calc_perc(df_p, chr_arm)
            df_p_perc = df_p_perc.set_index('chr_arm')
            top_cn_status = df_p_perc.apply(lambda x: x[x > 50].idxmax() if x.gt(50).any() else x.idxmax(), axis=1).tolist()[0]
            df_p.loc[df_p['CN_status']!=top_cn_status, 'CN_status'] = 'not_showing'
            dfs_chr_arm.append(df_p)
            
        
        if not df_q.empty:
            chr_arm = '%s_q'%(chr_)
            df_q_perc = calc_perc(df_q, chr_arm)
            df_q_perc = df_q_perc.set_index('chr_arm')
            top_cn_status = df_q_perc.apply(lambda x: x[x > 50].idxmax() if x.gt(50).any() else x.idxmax(), axis=1).tolist()[0]
            df_q.loc[df_q['CN_status']!=top_cn_status, 'CN_status'] = 'not_showing'
            dfs_chr_arm.append(df_q)
    
    df_chr_arm = pd.concat(dfs_chr_arm)
    df_chr_arm = df_chr_arm.reset_index(drop=True)
    return df_chr_arm
