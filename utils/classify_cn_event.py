import os
import sys
import numpy as np
import pandas as pd


def classify_cn_event_autosomal(CNt, A, B, ploidy):
    """
    Classify copy number status using CNt, allele counts A & B, and ploidy.
    Returns one of:
    biallelic_loss, mono_loss, neutral, gain, amplification
    """
    
    total_cn = A + B # Total copy number must equal A + B (for safety check)

    if CNt == 0 or total_cn == 0:
        return "biallelic_loss"     # A=0, B=0
    
    if CNt < ploidy:
        return "mono_loss"          # relative loss compared to ploidy
    
    if CNt == ploidy :
        return "neutral"
    
    if CNt < 7:
        if CNt > ploidy:
            relative_cn = CNt / ploidy if ploidy > 0 else 0
            
            if relative_cn >= 2.5:
                return "hyperamplification"
        
            if 2.0 <= relative_cn < 2.5:
                return "amplification"
        
            if 1.25 <= relative_cn < 2.0:
                return "gain"
            
            else:
                return 'neutral'
    else:
        return 'hyperamplification'

    return "un-known"


def classify_cn_event_chrX(CNt, A, B, ploidy):
    """
    Classify copy number status of X chromosome using CNt, allele counts A & B, and ploidy.
    Returns one of:
    biallelic_loss, mono_loss, neutral, gain, amplification
    """
    
    total_cn = A + B # Total copy number must equal A + B (for safety check)
    half_polidy = ploidy/2
    relative_cn = CNt / half_polidy if half_polidy > 0 else 0

    
    if CNt == 0 or total_cn == 0 or 0 <= relative_cn <= 0.1:
        return "biallelic_loss"     # A=0, B=0
    
    if 0.1 < relative_cn < 0.5:
        return "mono_loss"          
    
    if 0.5 <= relative_cn < 1.5 :
        return "neutral"
    
    if 1.5 <= relative_cn < 2.0:
        return "gain"
    
    if 2.0 <= relative_cn < 2.5:
        return "amplification"
    
    if relative_cn >= 2.5:
        return "hyperamplification"

    return "un-known"


def reformat_segment_df(df, purity=1.0, ploidy=2):
    
    df = df.rename(columns={'start':'start.pos', 'end':'end.pos'})
    df['cn_fractional'] = (ploidy * (2**df['log2']) - (1 - purity) * 2) / purity
    df['cn_fractional'] = df['cn_fractional'].clip(lower=0) #Handle edge cases (prevent negative copy numbers due to noise)
    df['CNt'] = df['cn_fractional'].round().astype(int)
    
    ## this only for exploratory visualization only ##
    df["A"] = np.ceil(df["CNt"] / 2).astype(int)
    df["B"] = np.floor(df["CNt"] / 2).astype(int)
    ##################################################
    
    df = df[['chromosome', 'start.pos', 'end.pos', 'CNt', 'A', 'B']]
    
    return df
