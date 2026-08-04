#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
磷酸化蛋白组学数据分析 v4（适配新数据 + 蛋白组校正）
- 对照组：KD（4样本），实验组：NLS（3样本）
- 预处理：零值填充（log2空间最小值 - 1.8*SD）
- 校正：磷酸强度 / 对应蛋白丰度（填充后）
- 差异分析：NLS vs KD
- 输出图表和表格（含校正后强度）
"""

import os
import re
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import ttest_ind, hypergeom
from statsmodels.stats.multitest import fdrcorrection
import warnings
warnings.filterwarnings('ignore')

# ============================================================================
# 0. 设置字体（Arial 用于文本，Times New Roman 用于数字）
# ============================================================================
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial']
plt.rcParams['axes.unicode_minus'] = False

def set_times_for_numbers(ax):
    for tick in ax.get_xticklabels():
        tick.set_fontname('Times New Roman')
    for tick in ax.get_yticklabels():
        tick.set_fontname('Times New Roman')

# ============================================================================
# 1. 设置路径和读取数据
# ============================================================================
input_path = r'C:\Helab\data\omic data\nlsTAK1 phosphoproteomic\nlsTAK1_phosphoproteomic.xlsx'
output_dir = os.path.join(os.path.dirname(input_path), 'analysis_results_v4')
os.makedirs(output_dir, exist_ok=True)

df = pd.read_excel(input_path)
print(f"成功读取数据，共 {len(df)} 行")

# ============================================================================
# 2. 提取磷酸化强度列、蛋白丰度列
# ============================================================================
kd_phos_cols = [c for c in df.columns if 'KD_' in c and 'MaxLFQ' in c]
nls_phos_cols = [c for c in df.columns if 'NLS_' in c and 'MaxLFQ' in c]
kd_prot_cols = [c for c in df.columns if 'proteomic_KD_' in c]
nls_prot_cols = [c for c in df.columns if 'proteomic_NLS_' in c]

print(f"KD 磷酸化强度列: {kd_phos_cols}")
print(f"NLS 磷酸化强度列: {nls_phos_cols}")
print(f"KD 蛋白丰度列: {kd_prot_cols}")
print(f"NLS 蛋白丰度列: {nls_prot_cols}")

# 将所有强度列放入DataFrame用于批量处理
phos_raw = df[kd_phos_cols + nls_phos_cols].copy()
prot_raw = df[kd_prot_cols + nls_prot_cols].copy()

# ============================================================================
# 3. 零值填充（log2空间最小值减去1.8*SD，MinProb）
# ============================================================================
def impute_minus_sd(series, sd_factor=1.8):
    non_zero = series[series > 0]
    if len(non_zero) == 0:
        return series
    log_vals = np.log2(non_zero)
    min_log = log_vals.min()
    sd_log = log_vals.std()
    if np.isnan(sd_log) or sd_log == 0:
        fill_value = min_log - 1.0
    else:
        fill_value = min_log - sd_factor * sd_log
    fill_value_orig = 2 ** fill_value
    if fill_value_orig <= 0:
        fill_value_orig = 1e-6
    return series.replace(0, fill_value_orig)

# 对磷酸化强度和蛋白丰度分别填充
phos_filled = phos_raw.copy()
for col in phos_filled.columns:
    phos_filled[col] = impute_minus_sd(phos_filled[col], sd_factor=1.8)

prot_filled = prot_raw.copy()
for col in prot_filled.columns:
    prot_filled[col] = impute_minus_sd(prot_filled[col], sd_factor=1.8)

print("磷酸化强度和蛋白丰度零值填充完成")

# ============================================================================
# 4. 过滤完全未检测到的行（原始磷酸化强度全为零）
# ============================================================================
keep_rows = (phos_raw > 0).any(axis=1)
print(f"原始行数: {len(df)}，至少一个样本有磷酸强度: {keep_rows.sum()}")
df = df[keep_rows].copy()
phos_filled = phos_filled.loc[keep_rows]
prot_filled = prot_filled.loc[keep_rows]

# ============================================================================
# 5. 蛋白组校正：磷酸化强度 / 蛋白丰度
# ============================================================================
kd_corrected = pd.DataFrame()
for phos_col, prot_col in zip(kd_phos_cols, kd_prot_cols):
    ratio = phos_filled[phos_col] / prot_filled[prot_col]
    kd_corrected[phos_col] = ratio

nls_corrected = pd.DataFrame()
for phos_col, prot_col in zip(nls_phos_cols, nls_prot_cols):
    ratio = phos_filled[phos_col] / prot_filled[prot_col]
    nls_corrected[phos_col] = ratio

all_corrected = pd.concat([kd_corrected, nls_corrected], axis=1)
all_corrected.to_csv(os.path.join(output_dir, 'corrected_intensities.csv'), index=False)
print("校正后的强度已保存至 corrected_intensities.csv")

# ============================================================================
# 6. 差异分析（基于校正后的强度）
# ============================================================================
kd_vals = all_corrected[kd_phos_cols]
nls_vals = all_corrected[nls_phos_cols]

df['KD_Mean'] = np.log2(kd_vals.mean(axis=1))
df['NLS_Mean'] = np.log2(nls_vals.mean(axis=1))
df['log2FC'] = df['NLS_Mean'] - df['KD_Mean']

p_vals = []
for i in range(len(df)):
    k = kd_vals.iloc[i].values
    n = nls_vals.iloc[i].values
    if len(k) >= 2 and len(n) >= 2:
        try:
            _, p = ttest_ind(k, n)
        except:
            p = np.nan
        p_vals.append(p)
    else:
        p_vals.append(np.nan)
df['P'] = p_vals
df['log10P'] = -np.log10(df['P'])
df['Significant'] = 'Not Significant'
df.loc[(df['log2FC'] > 1) & (df['P'] < 0.05), 'Significant'] = 'Upregulated'
df.loc[(df['log2FC'] < -1) & (df['P'] < 0.05), 'Significant'] = 'Downregulated'

print(f"上调 (NLS vs KD): {(df['Significant'] == 'Upregulated').sum()}")
print(f"下调: {(df['Significant'] == 'Downregulated').sum()}")
print(f"非显著: {(df['Significant'] == 'Not Significant').sum()}")

# ============================================================================
# 7. 统计蛋白质、肽段、磷酸化位点数量（原始水平）
# ============================================================================
if 'Protein' in df.columns:
    n_protein = df['Protein'].nunique()
elif 'Protein ID' in df.columns:
    n_protein = df['Protein ID'].nunique()
else:
    n_protein = len(df)

if 'Peptide Sequence' in df.columns:
    n_peptide = df['Peptide Sequence'].nunique()
else:
    n_peptide = len(df)

def count_phosphosites(mod_string):
    if pd.isna(mod_string):
        return 0
    pattern = r'\d+[STY]\(79\.9663\)'
    return len(re.findall(pattern, str(mod_string)))

if 'Assigned Modifications' in df.columns:
    df['Phosphosite_Count'] = df['Assigned Modifications'].apply(count_phosphosites)
    n_phosphosites = df['Phosphosite_Count'].sum()
else:
    n_phosphosites = 0

print(f"磷酸化蛋白数量: {n_protein}")
print(f"磷酸化肽段数量: {n_peptide}")
print(f"原始磷酸化位点计数（未去重）: {n_phosphosites}")

# ============================================================================
# 8. 解析磷酸化位点（绝对位置）
# ============================================================================
def parse_phosphosites(row, row_index):
    mod_str = row.get('Assigned Modifications', '')
    if pd.isna(mod_str):
        return []
    pattern = r'(\d+)([STY])\(79\.9663\)'
    matches = re.findall(pattern, mod_str)
    if not matches:
        return []
    start = row.get('Start', np.nan)
    results = []
    for pos_str, aa in matches:
        pos_in_peptide = int(pos_str)
        abs_pos = start + pos_in_peptide - 1 if not pd.isna(start) else None
        protein = row.get('Protein', row.get('Protein ID', ''))
        gene = row.get('Gene', '')
        if gene and abs_pos:
            site_label = f"{gene}-{aa}{abs_pos}"
        elif protein and abs_pos:
            site_label = f"{protein}-{aa}{abs_pos}"
        else:
            site_label = f"{aa}{pos_in_peptide}"
        site_short = f"{aa}{abs_pos}" if abs_pos else f"{aa}{pos_in_peptide}"
        results.append({
            'Peptide_Sequence': row.get('Peptide Sequence', ''),
            'Modified_Sequence': row.get('Modified Sequence', ''),
            'Protein': protein,
            'Gene': gene,
            'AA': aa,
            'Position_in_Peptide': pos_in_peptide,
            'Absolute_Position': abs_pos,
            'Site_Label': site_label,
            'Site_Short': site_short,
            'Row_Index': row_index,
            'log2FC': row.get('log2FC', np.nan),
            'P_value': row.get('P', np.nan),
            'Significant': row.get('Significant', 'Not Significant'),
            'NLS_Mean': row.get('NLS_Mean', np.nan),
            'KD_Mean': row.get('KD_Mean', np.nan),
        })
    return results

all_sites = []
for idx, row in df.iterrows():
    all_sites.extend(parse_phosphosites(row, idx))
sites_df = pd.DataFrame(all_sites)
print(f"总共解析出 {len(sites_df)} 个磷酸化位点记录（含冗余）")

sig_sites_raw = sites_df[sites_df['Significant'] != 'Not Significant'].copy()
sig_sites_raw.to_csv(os.path.join(output_dir, 'significant_phosphosites_raw.csv'), index=False)

# ============================================================================
# 9. 位点去重合并（按 Site_Label）
# ============================================================================
if not sites_df.empty:
    def aggregate_sites(g):
        log2fc_median = g['log2FC'].median()
        p_min = g['P_value'].min()
        sig_vals = g['Significant'].values
        if 'Upregulated' in sig_vals and 'Downregulated' in sig_vals:
            min_p_idx = g['P_value'].idxmin()
            sig_final = g.loc[min_p_idx, 'Significant']
        elif 'Upregulated' in sig_vals:
            sig_final = 'Upregulated'
        elif 'Downregulated' in sig_vals:
            sig_final = 'Downregulated'
        else:
            sig_final = 'Not Significant'
        return pd.Series({
            'log2FC': log2fc_median,
            'P_value': p_min,
            'Significant': sig_final,
            'log10P': -np.log10(p_min),
            'Peptide_Sequence': '; '.join(g['Peptide_Sequence'].unique()),
            'Protein': g['Protein'].iloc[0],
            'Gene': g['Gene'].iloc[0],
            'AA': g['AA'].iloc[0],
            'Absolute_Position': g['Absolute_Position'].iloc[0],
        })
    sites_df_unique = sites_df.groupby('Site_Label').apply(aggregate_sites).reset_index()
    print(f"去重后唯一位点数: {len(sites_df_unique)}")
else:
    sites_df_unique = sites_df.copy()

# 保存所有 unique 位点并统计 S/T/Y
sites_df_unique.to_csv(os.path.join(output_dir, 'all_phosphosites_unique.csv'), index=False)
if 'AA' in sites_df_unique.columns:
    aa_counts_all = sites_df_unique['AA'].value_counts()
    s_all = aa_counts_all.get('S', 0)
    t_all = aa_counts_all.get('T', 0)
    y_all = aa_counts_all.get('Y', 0)
    print(f"所有 unique 位点中: S={s_all}, T={t_all}, Y={y_all}")
    pd.DataFrame({'AA': ['S','T','Y'], 'Count': [s_all,t_all,y_all]}).to_csv(
        os.path.join(output_dir, 'all_phosphosites_AA_stats.csv'), index=False)

sig_sites_unique = sites_df_unique[sites_df_unique['Significant'] != 'Not Significant'].copy()
sig_sites_unique.to_csv(os.path.join(output_dir, 'significant_phosphosites_unique.csv'), index=False)
if 'AA' in sig_sites_unique.columns:
    aa_counts_sig = sig_sites_unique['AA'].value_counts()
    s_sig = aa_counts_sig.get('S', 0)
    t_sig = aa_counts_sig.get('T', 0)
    y_sig = aa_counts_sig.get('Y', 0)
    print(f"显著 unique 位点中: S={s_sig}, T={t_sig}, Y={y_sig}")
    pd.DataFrame({'AA': ['S','T','Y'], 'Count': [s_sig,t_sig,y_sig]}).to_csv(
        os.path.join(output_dir, 'significant_phosphosites_AA_stats.csv'), index=False)

# ============================================================================
# 10. Fig1: 磷酸化蛋白、肽段、位点数量柱状图
# ============================================================================
categories = ['Phospho-\nproteins', 'Phospho-\npeptides', 'Phospho-\nsites']
counts = [n_protein, n_peptide, len(sites_df_unique)]
fig1, ax = plt.subplots(figsize=(3, 2), dpi=300)
bars = ax.bar(categories, counts, color=["#CCCCCC", "#66C2A5", "#FC8D62"], edgecolor='black', linewidth=1)
ax.set_ylabel('Number', fontsize=10, fontname='Arial')
ax.set_title('Identified Phospho-entities', fontsize=10, fontname='Arial', fontweight='normal')
y_bottom = max(counts) * 0.005
for bar, count in zip(bars, counts):
    ax.text(bar.get_x() + bar.get_width()/2, y_bottom, f'{int(count)}', ha='center', va='bottom', fontsize=8, fontname='Times New Roman')
set_times_for_numbers(ax)
ax.tick_params(axis='y', labelsize=8)
ax.tick_params(axis='x', labelsize=10)
plt.tight_layout()
plt.savefig(os.path.join(output_dir, 'Fig1_Counts.pdf'), bbox_inches='tight')
plt.savefig(os.path.join(output_dir, 'Fig1_Counts.png'), bbox_inches='tight')
plt.close()
print("Fig1 已保存")

# ============================================================================
# 11. Fig2: 显著上下调磷酸化位点饼图（基于去重后的唯一位点）
# ============================================================================
up_sites = (sites_df_unique['Significant'] == 'Upregulated').sum()
down_sites = (sites_df_unique['Significant'] == 'Downregulated').sum()
ns_sites = (sites_df_unique['Significant'] == 'Not Significant').sum()
sizes = [up_sites, down_sites, ns_sites]
colors = ["#FC8D62", "#66C2A5", '#CCCCCC']
labels = ['Upregulated', 'Downregulated', 'Not Significant']
total = sum(sizes)
pcts = [s/total*100 for s in sizes]
text_strs = [f'{pct:.1f}%\n({size})' for pct, size in zip(pcts, sizes)]

fig2, ax = plt.subplots(figsize=(3, 3), dpi=300)
wedges, texts = ax.pie(sizes, labels=None, colors=colors, startangle=90, autopct=None)[:2]
ax.legend(wedges, labels, title="Phosphosite regulation", loc="center left", bbox_to_anchor=(1, 0, 0.5, 1), fontsize=6, title_fontsize=8, frameon=False)

angle_offset = [-0.5, 0.5, 0.0]
radius = [0.7, 0.65, 0.7]
for i, wedge in enumerate(wedges):
    theta1, theta2 = wedge.theta1, wedge.theta2
    mid_angle_deg = (theta1 + theta2) / 2.0
    mid_angle_rad = np.radians(mid_angle_deg)
    final_angle_rad = mid_angle_rad + angle_offset[i]
    x = radius[i] * np.cos(final_angle_rad)
    y = radius[i] * np.sin(final_angle_rad)
    ax.text(x, y, text_strs[i], ha='center', va='center', fontsize=6, fontname='Arial', color='black', fontweight='normal')
plt.tight_layout()
plt.savefig(os.path.join(output_dir, 'Fig2_Pie_Phosphosites.pdf'), bbox_inches='tight')
plt.savefig(os.path.join(output_dir, 'Fig2_Pie_Phosphosites.png'), bbox_inches='tight')
plt.close()
print("Fig2 已保存")

# ============================================================================
# 12. Fig3: 有>1个显著位点的蛋白数量饼图（占总磷酸化蛋白比例）
# ============================================================================
if len(sites_df_unique) > 0:
    protein_col = 'Gene' if 'Gene' in sites_df_unique.columns and sites_df_unique['Gene'].notna().any() else 'Protein'
    sig_protein_counts = sites_df_unique[sites_df_unique['Significant'] != 'Not Significant'].groupby(protein_col).size()
    single = (sig_protein_counts == 1).sum()
    multi = (sig_protein_counts > 1).sum()
    total_phosphoproteins = n_protein
    no_sig = total_phosphoproteins - (single + multi)
    sizes = [multi, single, no_sig]
    labels = ['Multiple significant sites (>1)', 'Single significant site', 'No significant site']
    colors = ['#FC8D62', '#66C2A5', '#CCCCCC']
    total = sum(sizes)
    label_texts = [f'{s/total*100:.1f}% ({s})' for s in sizes]
    fig3, ax = plt.subplots(figsize=(3, 3), dpi=300)
    wedges, texts = ax.pie(sizes, labels=None, colors=colors, startangle=90, autopct=None)[:2]
    angle_offset = [-0.3, 0.3, 0.0]
    radius = [0.7, 0.7, 0.7]
    for i, wedge in enumerate(wedges):
        theta1, theta2 = wedge.theta1, wedge.theta2
        mid_angle_deg = (theta1 + theta2) / 2.0
        mid_angle_rad = np.radians(mid_angle_deg)
        final_angle_rad = mid_angle_rad + angle_offset[i]
        x = radius[i] * np.cos(final_angle_rad)
        y = radius[i] * np.sin(final_angle_rad)
        ax.text(x, y, label_texts[i], ha='center', va='center', fontsize=6, fontname='Arial', color='black', fontweight='normal')
    ax.legend(wedges, labels, title="Phosphoprotein distribution", loc="center left", bbox_to_anchor=(1, 0, 0.5, 1), fontsize=6, title_fontsize=8, frameon=False)
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, 'Fig3_Proteins_Sites_Distribution.pdf'), bbox_inches='tight')
    plt.savefig(os.path.join(output_dir, 'Fig3_Proteins_Sites_Distribution.png'), bbox_inches='tight')
    plt.close()
    print("Fig3 已保存")
    print(f"具有多个显著位点的蛋白占比: {multi/total_phosphoproteins*100:.1f}% ({multi}/{total_phosphoproteins})")
else:
    print("无位点数据，跳过 Fig3")

# ============================================================================
# 13. 通路富集分析（KEGG）
# ============================================================================
# ---------- 用户选择：指定用于富集分析的位点类型 ----------
# 选项：'all' 全部显著位点（默认），'up' 仅上调，'down' 仅下调
enrichment_choice = 'up'   # 可手动改为 'all' 或 'down'

gmt_file_path = r'C:\Helab\experimental protocol\codes\Enrichr_Libraries\KEGG_2019_Mouse.txt'

def parse_gmt(file_path):
    pathways = {}
    with open(file_path, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line: continue
            parts = line.split('\t')
            if len(parts) < 3: continue
            pathway_name = parts[0]
            genes = parts[2:]
            pathways[pathway_name] = [g.strip().upper() for g in genes if g.strip()]
    return pathways

def hypergeometric_test(gene_list, pathway_genes, background):
    overlap = set(gene_list) & set(pathway_genes)
    k = len(overlap)
    q = len(pathway_genes)
    m = len(gene_list)
    n = background - q
    p = hypergeom.sf(k-1, background, q, m)
    return p, list(overlap)

try:
    # 根据选择筛选位点
    if enrichment_choice == 'up':
        sig_subset = sites_df_unique[sites_df_unique['Significant'] == 'Upregulated']
        choice_label = 'upregulated'
    elif enrichment_choice == 'down':
        sig_subset = sites_df_unique[sites_df_unique['Significant'] == 'Downregulated']
        choice_label = 'downregulated'
    else:  # 'all'
        sig_subset = sites_df_unique[sites_df_unique['Significant'] != 'Not Significant']
        choice_label = 'all_significant'

    sig_genes = sig_subset['Gene'].dropna().unique().tolist()
    print(f"用于富集分析的基因数: {len(sig_genes)} (选择: {enrichment_choice})")

    if len(sig_genes) < 5:
        print(f"基因数不足 ({len(sig_genes)})，跳过富集分析")
    else:
        sig_genes_upper = [gene.upper() for gene in sig_genes if isinstance(gene, str)]
        print(f"用于分析的基因列表数量: {len(sig_genes_upper)}")
        pathways = parse_gmt(gmt_file_path)
        print(f"解析到 {len(pathways)} 个通路")
        background = 20000
        results = []
        for pathway, genes in pathways.items():
            p_val, overlap_genes = hypergeometric_test(sig_genes_upper, genes, background)
            if len(overlap_genes) > 0:
                results.append({
                    'Term': pathway,
                    'P-value': p_val,
                    'Genes': ';'.join(overlap_genes),
                    'Gene_count': len(overlap_genes),
                    'Odds_Ratio': (len(overlap_genes) / (len(sig_genes_upper) - len(overlap_genes))) / (len(genes) / (background - len(genes))) if len(overlap_genes) != len(sig_genes_upper) else np.nan
                })
        if results:
            res_df = pd.DataFrame(results)
            reject, qvals = fdrcorrection(res_df['P-value'].values)
            res_df['Q-value'] = qvals
            res_df = res_df[res_df['Q-value'] < 0.05].copy()
            if not res_df.empty:
                res_df = res_df.sort_values('P-value').head(6).copy()
                res_df['log10p'] = -np.log10(res_df['Q-value'])
                res_df['Enrichment_factor'] = res_df['Odds_Ratio']
                fig4, ax = plt.subplots(figsize=(3, 3), dpi=300)
                sc = ax.scatter(res_df['Enrichment_factor'], res_df['log10p'],
                                s=res_df['Gene_count']*10, c=res_df['Q-value'],
                                cmap='Reds', alpha=0.8, edgecolors='black', linewidth=0.5)
                try:
                    from adjustText import adjust_text
                except ImportError:
                    adjust_text = None
                    print("提示: 安装 adjustText 可优化标签布局: pip install adjustText")
                texts = []
                for _, row in res_df.iterrows():
                    term = row['Term']
                    if len(term) > 40:
                        term = term[:37] + '...'
                    texts.append(ax.text(row['Enrichment_factor'], row['log10p'], term, fontsize=6, fontname='Arial', alpha=0.7))
                if adjust_text is not None:
                    adjust_text(texts, only_move={'points':'xy', 'text':'xy'}, lim=500, expand_points=(1.5,1.5), expand_text=(1.2,1.2))
                ax.set_xlabel('Enrichment factor (Odds Ratio)', fontsize=8, fontname='Arial')
                ax.set_ylabel(r'$-\log_{10} \mathrm{FDR\text{-}corrected\ p\text{-}value}$', fontsize=8, fontname='Arial')
                ax.set_title(f'KEGG Pathway Enrichment ({choice_label})', fontsize=10, fontname='Arial', fontweight='normal')
                ax.axhline(y=-np.log10(0.05), color='gray', linestyle='--', alpha=0.5)
                ax.set_xlim(4, 12)
                ax.set_ylim(2, 12)
                for tick in ax.get_xticklabels():
                    tick.set_fontname('Times New Roman')
                    tick.set_fontsize(6)
                for tick in ax.get_yticklabels():
                    tick.set_fontname('Times New Roman')
                    tick.set_fontsize(6)
                cbar = plt.colorbar(sc, ax=ax)
                cbar.set_label('FDR-corrected p-value', fontsize=8, fontname='Arial')
                cbar.ax.tick_params(labelsize=6)
                for label in cbar.ax.get_yticklabels():
                    label.set_fontname('Times New Roman')
                    label.set_fontsize(6)
                plt.tight_layout()
                # 保存时在文件名中加入选择标识
                fname_suffix = f"_{choice_label}" if enrichment_choice != 'all' else ""
                plt.savefig(os.path.join(output_dir, f'Fig3_Enrichment_Scatter{fname_suffix}.pdf'), bbox_inches='tight')
                plt.savefig(os.path.join(output_dir, f'Fig3_Enrichment_Scatter{fname_suffix}.png'), bbox_inches='tight')
                plt.close()
                print(f"Fig3 富集散点图已保存 (选择: {choice_label})")
                res_df.to_csv(os.path.join(output_dir, f'Enrichment_results_{choice_label}.csv'), index=False)
            else:
                print("FDR 校正后无显著通路")
        else:
            print("没有找到任何有重叠基因的通路")
except Exception as e:
    print(f"富集分析出错: {e}")
    import traceback
    traceback.print_exc()

# ============================================================================
# 14. 火山图（候选位点）
# ============================================================================
candidates = {
    'GluN2B-S920':   {'pattern': r'GluN2B.*S920|Grin2b.*S920',   'color': "#120FDF", 'size': 100, 'marker': '*', 'priority': 1},
    'Cacng3-S302':   {'pattern': r'Cacng3.*S302',   'color': "#120FDF", 'size': 30, 'marker': 'D', 'priority': 2},
    'Dlg4-S585':    {'pattern': r'Dlg4.*S585',    'color': '#120FDF', 'size': 30, 'marker': 'D', 'priority': 2},
    'Cdkl5-T375/S377': {'pattern': r'Cdkl5.*T375|Cdkl5.*S377', 'color': '#120FDF', 'size': 30, 'marker': 'D', 'priority': 2}
}
sites_df_unique['Candidate'] = 'Other'
for name, info in candidates.items():
    mask = sites_df_unique['Site_Label'].str.contains(info['pattern'], case=False, na=False, regex=True)
    sites_df_unique.loc[mask, 'Candidate'] = name

sites_df_unique['log10P'] = -np.log10(sites_df_unique['P_value'])
sites_df_unique['Plot_Group'] = 'Not Significant'
sites_df_unique.loc[(sites_df_unique['log2FC'] > 1) & (sites_df_unique['P_value'] < 0.05), 'Plot_Group'] = 'Upregulated'
sites_df_unique.loc[(sites_df_unique['log2FC'] < -1) & (sites_df_unique['P_value'] < 0.05), 'Plot_Group'] = 'Downregulated'

fig5, ax = plt.subplots(figsize=(3, 3), dpi=300)
ax.set_facecolor('#f9f9f9')
ns = sites_df_unique[sites_df_unique['Plot_Group'] == 'Not Significant']
down = sites_df_unique[sites_df_unique['Plot_Group'] == 'Downregulated']
up = sites_df_unique[sites_df_unique['Plot_Group'] == 'Upregulated']
ax.scatter(ns['log2FC'], ns['log10P'], alpha=0.4, s=5, c='#CCCCCC', edgecolors='none', label='Not significant')
ax.scatter(down['log2FC'], down['log10P'], alpha=0.6, s=15, c='#377EB8', edgecolors='black', linewidth=0.5, label='Downregulated')
ax.scatter(up['log2FC'], up['log10P'], alpha=0.8, s=25, c='#E41A1C', edgecolors='black', linewidth=0.5, label='Upregulated')
for name, info in candidates.items():
    cand = sites_df_unique[sites_df_unique['Candidate'] == name]
    if not cand.empty:
        if len(cand) > 1:
            cand = cand.loc[cand['P_value'].idxmin()]
            cand = pd.DataFrame([cand])
        for _, row in cand.iterrows():
            lfc = row['log2FC']
            lp = row['log10P']
            ax.scatter(lfc, lp, s=info['size'], c=info['color'], marker=info['marker'],
                       edgecolors='gold' if info['priority']==1 else 'black',
                       linewidth=0.5, zorder=10)
            fontsize = 6 if info['priority'] == 1 else 4
            weight = 'bold' if info['priority'] == 1 else 'normal'
            ax.annotate(f'{name}', xy=(lfc, lp), xytext=(6, 6) if info['priority']==1 else (5, 5),
                        textcoords='offset points', fontsize=fontsize, fontweight=weight,
                        fontname='Arial', color=info['color'],
                        bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.8))
ax.axhline(y=-np.log10(0.05), color='red', linestyle='--', alpha=0.6, label='p = 0.05')
ax.axvline(x=1, color='gray', linestyle='--', alpha=0.5)
ax.axvline(x=-1, color='gray', linestyle='--', alpha=0.5)
ax.set_xlabel(r'$\log_2(\mathrm{NLS/KD\ Fold\ Change})$', fontsize=8, fontname='Arial')
ax.set_ylabel(r'$-\log_{10}(\mathrm{P\text{-}value})$', fontsize=8, fontname='Arial')
ax.set_title('Phosphoproteomics Differential Analysis\nNLS vs KD', fontsize=10, fontname='Arial', fontweight='normal')
ax.legend(loc='upper right', fontsize=6, framealpha=0.8)
ax.tick_params(axis='both', labelsize=6)
for tick in ax.get_xticklabels(): tick.set_fontname('Times New Roman')
for tick in ax.get_yticklabels(): tick.set_fontname('Times New Roman')
plt.tight_layout()
plt.savefig(os.path.join(output_dir, 'Volcano_Plot_Candidates.pdf'), bbox_inches='tight')
plt.savefig(os.path.join(output_dir, 'Volcano_Plot_Candidates.png'), bbox_inches='tight')
plt.close()
print("火山图已保存")

# ============================================================================
# 15. 保存差异分析结果（含磷酸化位点信息）
# ============================================================================
if not sites_df.empty and 'Row_Index' in sites_df.columns:
    site_per_row = sites_df.groupby('Row_Index')['Site_Short'].apply(
        lambda x: '; '.join(sorted(set(x)))
    )
    df['Phosphosites'] = df.index.map(site_per_row).fillna('')
else:
    df['Phosphosites'] = ''

out_cols = ['Peptide Sequence', 'Modified Sequence', 'Protein', 'Gene', 
            'KD_Mean', 'NLS_Mean', 'log2FC', 'P', 'log10P', 'Significant', 'Phosphosites']
exist_cols = [c for c in out_cols if c in df.columns]
df[exist_cols].to_csv(os.path.join(output_dir, 'differential_results_corrected.csv'), index=False)

print(f"\n所有分析完成！结果保存在: {output_dir}")