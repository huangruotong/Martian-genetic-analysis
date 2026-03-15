# -*- coding: utf-8 -*-
import collections
#import matplotlib.pyplot as plt
"""
Spyder Editor

This is a temporary script file.
"""

#Task 1: Nucleotides
def read_fasta_gene(file): #对文件进行操作，读取文件，专门给gene文件
    sequence = "" #定义了一个新的变量，为了储存之后的数据
    with open(file,'r') as f: #打开文件只读
        for line in f:
            line = line.strip()
            
            for char in line: #在文件里有不属于DNA的元素就跳过它
                if char =="N":
                    continue
                sequence += char
                
    return sequence #返回序列行

def read_fasta(file):
    sequence = ""
    with open(file,'r') as f:
        for line in f:
            line = line.strip()
            
        for char in line:
            sequence += char
        
    return sequence

def nucleotides():
    dna_seq = read_fasta_gene("D:/student_17/gene_a.fa")#读取文件里面的内容，dna元素
    rna_seq = read_fasta("D:/student_17/rna_a.fa")
    protein_seq = read_fasta("D:/student_17/protein_a.fa")
    dna_b_seq = read_fasta_gene("D:/student_17/gene_b.fa")
    
    print("1.Identifying the symols")
    
    dna_symbols = set (dna_seq) #将原本的元素，变成一个集合，赋值给变量
    rna_symbols = set(rna_seq) #并移除所有重复的元素，只为了收集存储所包含的元素
    all_symbols = dna_symbols.union(rna_symbols) #获得所包含的全部元素
    
    print(f"The symbols of DNA: {sorted(list(dna_symbols))}")
    print(f"The symbols of RNA: {sorted(list(rna_symbols))}")
    print(f"The difference of DNA and RNA: {dna_symbols.symmetric_difference(rna_symbols)}")
    
    print("2.Quantify patterns")
    
    dna_count = collections.Counter(dna_seq) #记录元素出现次数
    rna_count = collections.Counter(rna_seq)
    
    dna_len = len(dna_seq) #获取总长度
    rna_len = len(rna_seq)
    
    
    

    dna_freqs = {symbol : count / dna_len for symbol, count in dna_count.items()} #频率的计算
    rna_freqs = {symbol : count / rna_len for symbol, count in rna_count.items()}
    
    print(f"The total of length of DNA: {dna_len}")
    print(f"The Frequency of DNA: {dna_freqs}")
    print(f"The total of length of RNA:  {rna_len}")
    print(f"THe Frequency of RNA: {rna_freqs}")
    print(f"All of symbols: {all_symbols}")
    
    print("-"*30)
    
    return dna_seq, rna_seq,protein_seq,dna_b_seq
    #-------------------------------------
    
    
    #Task 2 Transcription Key
def transcription(dna_seq):
    
    transcription_key = { #根据文件直接得到匹配规则
        'T' : 'U',
        'A' : 'Z',
        'C' : 'X',
        'B' : 'Y'}
    
    rna_sequence = "" #为了存入转录后的结果
    
    for base in dna_seq: 
        if base in transcription_key: #如当dna的base值，出现在字典中
            rna_sequence += transcription_key[base] #那就存入相对于的匹配规则
    
    return rna_sequence #返回的是dna转录后的序列
        
    #-------------------------------------
    
    
    #Task 3 Codon length
def amino_acids_table(generated_rna, protein_seq): #氨基酸的组成表，也为了得到氨基酸的个数
    
    protein_len = len(protein_seq)
    
    
    amino_acids_list = []
    i = 0
    
    while i < protein_len:
        char1 = protein_seq[i] #只有字符串，元组，列表可以用中括号索引，这里是为字符串
        
        if char1.isupper():
            i = i + 1
            char2 = protein_seq[i]
            
            if char2.islower():
                amino_acids = char1 + char2
                amino_acids_list.append(amino_acids)
                
            else:
                amino_acids = char1
                amino_acids_list.append(amino_acids)
                
        else:
            i = i + 1
            continue
    
    return amino_acids_list
 
def codon_length(generated_rna, protein_seq, amino_acids_list1):
    
    amino_acids_len = len(amino_acids_list1)
    mrna_len = len(generated_rna)
    codon_len = mrna_len / (amino_acids_len) #密码子长度为总碱基数除以氨基酸个数
    codon_len = round(codon_len) #四舍五入，密码子为整数
    print(f"Codon length: {codon_len}")
    
    return codon_len

    #-------------------------------------
    
    #Task 4 Codon table
    
def codon_table(protein_seq, rna_seq1,codon_len,amino_acids_list1):
    
    codon_len = 2
    codon_table1 = {} #创建空的密码子表，方便后续放进去
    
    max_index = len(amino_acids_list1)
    
    for i in range(0, len(rna_seq1), codon_len): #从0开始，结束为rna长度，步长为密码子长度
        codon = rna_seq1[i:i + codon_len] #切片功能，开始为i，结束为i+condon，i是在for循环里，所以每次移动为2
        amino_acids_index = i // codon_len #确定是第几个氨基酸，i为密码子当前位置，除以密码子长度2，就能知道当前在第几个氨基酸
        
        if amino_acids_index < max_index:
            match_char = amino_acids_list1[amino_acids_index]
            codon_table1[codon] = match_char
            
    return codon_table1

    
    #-------------------------------------
    
    #Task 5 Transcription and Translation
def translation_dnab(rna_b_seq,codon_table1):
    codon_len = 2
    protein_b =[]
    
    for i in range(0, len(rna_b_seq), codon_len):
        codon = rna_b_seq[i:i + codon_len]
        
        if codon in codon_table1:
            amino_acids_b = codon_table1[codon]
            protein_b.append(amino_acids_b)
            
    return protein_b
    
    #-------------------------------------
    

if __name__ =="__main__":
    print("Task 1:")
    dna_seq1, rna_seq1,protein_seq, dna_b_seq = nucleotides() #将文件里获得的需要存储在这里
    generated_rna = transcription(dna_seq1) #转录后的序列储存在这里
    
    print("Task 2:")
    print(f"Original DNA Length: {len(dna_seq1)}")
    print(f"Generated RNA Length: {len(generated_rna)}")
    
    if len(generated_rna) == len(rna_seq1) and rna_seq1 == generated_rna:
        print("Generated RNA MATCHES the RNA file sequence, matche rules is right!")
    else:
        print("Error")
        
    print("-"*30)
    
    print("Task 3:")
    amino_acids_list1 = amino_acids_table(generated_rna, protein_seq)
    print("The list of amino acids:")
    print(amino_acids_list1)
    codon_len = codon_length(generated_rna, protein_seq, amino_acids_list1)
    
    print("-"*30)
    
    print("Task 4:")
    codon_table1 = codon_table(protein_seq, rna_seq1, codon_len,amino_acids_list1)
    print("The codon table:")
    print(codon_table1)
    
    print("-"*30)
    
    print("Task 5:")
    rna_b_seq = transcription(dna_b_seq) #将geneB放进去，获得rnaB
    rna_b_symbols = set(rna_b_seq) #收集rna_b里面的元素，目标是查看是否出错
    rna_b_len = len(rna_b_symbols)
    print(f"The symbol of mRNA_b: {sorted(list(rna_b_symbols))}")
    print(f"The length of mRNA_b:{rna_b_len}")
    print(f"The RNA_b sequence: {rna_b_seq}")
    protein_b_seq = translation_dnab(rna_b_seq,codon_table1)
    print("The amino acid sequences of DNA_b: ")
    print(protein_b_seq)