#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
肽段理化性质计算程序
计算AMP（抗菌肽）的四个关键理化参数：
1. 标准化疏水性（GRAVY值）
2. 净电荷（pH=7.0）
3. 等电点（pI）
4. Boman指数
"""

from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
import pandas as pd
import re
import sys

# Boman指数的氨基酸自由能值（kcal/mol）
BOMAN_VALUES = {
    'A': 0.31, 'R': -1.01, 'N': -0.60, 'D': -0.77, 'C': 1.54,
    'Q': -0.22, 'E': -0.64, 'G': 0.00, 'H': 0.13, 'I': 1.80,
    'L': 1.70, 'K': -0.99, 'M': 1.23, 'F': 1.79, 'P': 0.72,
    'S': -0.04, 'T': 0.26, 'W': 2.25, 'Y': 0.96, 'V': 1.22
}

def is_natural_amino_acid_sequence(sequence):
    """
    检查序列是否只包含天然氨基酸
    """
    # 标准20种氨基酸
    natural_aa = set('ACDEFGHIKLMNPQRSTVWY')
    sequence_aa = set(sequence.upper())
    return sequence_aa.issubset(natural_aa)

def calculate_boman_index(sequence):
    """
    计算Boman指数
    Boman指数 = Σ(每个氨基酸的自由能值) / 序列长度
    """
    if not sequence:
        return None
    
    total_energy = sum(BOMAN_VALUES.get(aa, 0) for aa in sequence.upper())
    return total_energy / len(sequence)

def calculate_peptide_properties(fasta_file, output_file=None):
    """
    计算FASTA文件中所有肽段的理化性质
    
    参数:
    fasta_file: 输入的FASTA文件路径
    output_file: 输出CSV文件路径（可选）
    
    返回:
    包含所有计算结果的DataFrame
    """
    results = []
    total_sequences = 0
    valid_sequences = 0
    
    print("开始处理FASTA文件...")
    
    try:
        for record in SeqIO.parse(fasta_file, "fasta"):
            total_sequences += 1
            
            # 获取序列ID和序列
            seq_id = record.id
            sequence = str(record.seq).rstrip('*')  # 移除终止符号*
            
            # 检查是否只包含天然氨基酸
            if not is_natural_amino_acid_sequence(sequence):
                print(f"跳过包含非天然氨基酸的序列: {seq_id}")
                continue
            
            # 检查序列长度
            if len(sequence) == 0:
                print(f"跳过空序列: {seq_id}")
                continue
            
            valid_sequences += 1
            
            try:
                # 使用Biopython的ProteinAnalysis进行计算
                protein_analysis = ProteinAnalysis(sequence)
                
                # 1. 标准化疏水性（GRAVY值）
                gravy = protein_analysis.gravy()
                
                # 2. 净电荷（pH=7.0）
                net_charge = protein_analysis.charge_at_pH(7.0)
                
                # 3. 等电点
                isoelectric_point = protein_analysis.isoelectric_point()
                
                # 4. Boman指数
                boman_index = calculate_boman_index(sequence)
                
                # 保存结果
                results.append({
                    'sequence_id': seq_id,
                    'sequence': sequence,
                    'length': len(sequence),
                    'gravy_hydrophobicity': round(gravy, 4),
                    'net_charge_pH7': round(net_charge, 4),
                    'isoelectric_point': round(isoelectric_point, 4),
                    'boman_index': round(boman_index, 4) if boman_index is not None else None
                })
                
                # 显示进度
                if valid_sequences % 100 == 0:
                    print(f"已处理 {valid_sequences} 个有效序列...")
                    
            except Exception as e:
                print(f"计算序列 {seq_id} 时出错: {str(e)}")
                continue
    
    except FileNotFoundError:
        print(f"错误：找不到文件 {fasta_file}")
        return None
    except Exception as e:
        print(f"读取文件时出错: {str(e)}")
        return None
    
    # 创建DataFrame
    df = pd.DataFrame(results)
    
    print(f"\n处理完成!")
    print(f"总序列数: {total_sequences}")
    print(f"有效序列数: {valid_sequences}")
    print(f"成功计算: {len(df)} 个序列")
    
    # 显示统计信息
    if len(df) > 0:
        print(f"\n理化性质统计:")
        print(f"序列长度范围: {df['length'].min()} - {df['length'].max()}")
        print(f"GRAVY值范围: {df['gravy_hydrophobicity'].min():.4f} - {df['gravy_hydrophobicity'].max():.4f}")
        print(f"净电荷范围: {df['net_charge_pH7'].min():.4f} - {df['net_charge_pH7'].max():.4f}")
        print(f"等电点范围: {df['isoelectric_point'].min():.4f} - {df['isoelectric_point'].max():.4f}")
        print(f"Boman指数范围: {df['boman_index'].min():.4f} - {df['boman_index'].max():.4f}")
    
    # 保存结果到CSV文件
    if output_file:
        df.to_csv(output_file, index=False)
        print(f"\n结果已保存到: {output_file}")
    
    return df

def main():
    """
    主函数
    """
    # 输入文件路径
    input_file = "human_AMP.faa"
    
    # 输出文件路径
    output_file = "human_AMP.csv"
    
    print("=== 肽段理化性质计算程序 ===")
    print(f"输入文件: {input_file}")
    print(f"输出文件: {output_file}")
    print("-" * 50)
    
    # 计算理化性质
    results_df = calculate_peptide_properties(input_file, output_file)
    
    if results_df is not None and len(results_df) > 0:
        print("\n前5个结果预览:")
        print(results_df.head())
        
        # 可选：生成简单的统计报告
        print(f"\n=== 统计报告 ===")
        print(results_df[['gravy_hydrophobicity', 'net_charge_pH7', 'isoelectric_point', 'boman_index']].describe())

if __name__ == "__main__":
    main()
