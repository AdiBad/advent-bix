"""
Goal: Find the largest substring present in given FASTA file according
to a list of accepted substrings.
"""
import pandas as pd
from Bio import SeqIO

proteome_fasta = r'D:\CodingProjects\advent-bix\data\day_1\human_proteome.fasta'
# read nan value as string
nouns_list=pd.read_csv(
    r'D:\CodingProjects\advent-bix\data\day_1\nouns.txt',
    header=None, keep_default_na=False, na_values=[''])
# sort nouns by length for quick search
nouns_list['len']=[len(x[0]) for x in nouns_list.values]
sequence = "".join([str(rec.seq).lower() 
                    for rec in SeqIO.parse(proteome_fasta, 'fasta')])
for noun in nouns_list.sort_values(by='len', ascending=False).values:
    if noun[0] in sequence:
        print(noun)
        break
# REVERSAL
