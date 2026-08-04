#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
独立通路富集分析脚本 (GOAnalysis.py)
功能：从 significant_phosphosites_unique.csv 读取基因，进行 KEGG/GO_BP/GO_CC 富集分析，
      生成散点图，并优化标签避让。
新增：支持选择上调 (up)、下调 (down) 或全部显著 (all) 蛋白进行富集。
"""

import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import hypergeom
from statsmodels.stats.multitest import fdrcorrection
import random

# ============================================================================
# 1. 用户配置部分
# ============================================================================
INPUT_CSV = r'C:\Helab\data\omic data\nlsTAK1 phosphoproteomic\analysis_results_v4\GO analysis\significant_phosphosites_unique.csv'
OUTPUT_DIR = os.path.join(os.path.dirname(INPUT_CSV), 'Enrichment_Results')

# ----- 新增：选择富集用的位点类型 -----
ENRICHMENT_CHOICE = 'up'   # 可选 'all'（全部显著）, 'up'（仅上调）, 'down'（仅下调）

GMT_FILES = {
    'GO_MF': r'C:\Helab\experimental protocol\codes\Enrichr_Libraries\GO_Molecular_Function_2026.txt',  # 若实际是 KEGG，请修改文件名
    'GO_BP': r'C:\Helab\experimental protocol\codes\Enrichr_Libraries\GO_Biological_Process_2026.txt',
    'GO_CC': r'C:\Helab\experimental protocol\codes\Enrichr_Libraries\GO_Cellular_Component_2026.txt',
}

# 每个库的独立配置（键名需与 GMT_FILES 一致）
LIBRARY_CONFIGS = {
    'GO_MF': {   # 修正键名
        'top_n': 5,
        # 'specific_terms': ['Glutamatergic synapse', 'Calcium signaling pathway'],  # 可自定义具体通路
        'figsize': (2.5, 2),
        'x_lim': None,
        'y_lim': None,
        'point_factor': 3,
        'title_prefix': '',
        'font_size_title': 10,
        'font_size_label': 8,
        'font_size_tick': 6,
        'expand_points': (2.0, 2.0),
        'expand_text': (1.5, 1.5),
    },
    'GO_BP': {
        'top_n': 5,
        'figsize': (2.5, 2),
        'x_lim': None,
        'y_lim': None,
        'point_factor': 3,
        'title_prefix': '',
        'font_size_title': 10,
        'font_size_label': 8,
        'font_size_tick': 6,
        'expand_points': (2.0, 2.0),
        'expand_text': (1.5, 1.5),
    },
    'GO_CC': {
        'top_n': 5,
        'figsize': (2.5, 2),
        'x_lim': None,
        'y_lim': None,
        'point_factor': 3,
        'title_prefix': '',
        'font_size_title': 10,
        'font_size_label': 8,
        'font_size_tick': 6,
        'expand_points': (2.0, 2.0),
        'expand_text': (1.5, 1.5),
    },
}

DEFAULT_CONFIG = {
    'top_n': 6,
    'figsize': (2.5, 2),
    'x_lim': None,
    'y_lim': None,
    'point_factor': 3,
    'title_prefix': '',
    'font_size_title': 10,
    'font_size_label': 8,
    'font_size_tick': 6,
    'expand_points': (2.0, 2.0),
    'expand_text': (1.5, 1.5),
}

# ============================================================================
# 辅助函数（保持不变）
# ============================================================================
def parse_gmt(file_path):
    pathways = {}
    with open(file_path, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) < 3:
                continue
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
    p = hypergeom.sf(k-1, background, q, m) if k > 0 else 1.0
    return p, list(overlap)

def run_enrichment(gene_list, gmt_path, background=20000, p_cutoff=0.05):
    pathways = parse_gmt(gmt_path)
    print(f"  解析到 {len(pathways)} 个通路")
    results = []
    for pathway, genes in pathways.items():
        p_val, overlap_genes = hypergeometric_test(gene_list, genes, background)
        if len(overlap_genes) > 0:
            a = len(overlap_genes)
            b = len(gene_list) - a
            c = len(genes) - a
            d = background - len(genes) - b
            if b == 0 or c == 0 or d == 0:
                odds_ratio = np.nan
            else:
                odds_ratio = (a / b) / (c / d)
            results.append({
                'Term': pathway,
                'P-value': p_val,
                'Genes': ';'.join(overlap_genes),
                'Gene_count': a,
                'Odds_Ratio': odds_ratio
            })
    if not results:
        return pd.DataFrame()
    res_df = pd.DataFrame(results)
    _, qvals = fdrcorrection(res_df['P-value'].values)
    res_df['Q-value'] = qvals
    if p_cutoff is not None:
        res_df = res_df[res_df['Q-value'] < p_cutoff]
    return res_df

def plot_enrichment_scatter(res_df, library_name, config, output_dir, choice_label):
    if res_df.empty:
        print(f"  {library_name}: 无富集结果，跳过绘图")
        return

    # 确定要展示的通路
    if config.get('specific_terms') and len(config['specific_terms']) > 0:
        terms_lower = [t.lower() for t in config['specific_terms']]
        mask = res_df['Term'].str.lower().isin(terms_lower)
        plot_df = res_df[mask].copy()
        if plot_df.empty:
            print(f"  {library_name}: 指定的通路未找到，改用 Top {config.get('top_n', 6)}")
            plot_df = res_df.sort_values('Q-value').head(config.get('top_n', 6)).copy()
    else:
        top_n = config.get('top_n', 6)
        if top_n is not None and top_n > 0:
            plot_df = res_df.sort_values('Q-value').head(top_n).copy()
        else:
            plot_df = res_df.copy()

    if plot_df.empty:
        print(f"  {library_name}: 无可展示的通路")
        return

    plot_df['log10p'] = -np.log10(plot_df['Q-value'])
    plot_df['Enrichment_factor'] = plot_df['Odds_Ratio']

    figsize = config.get('figsize', (3, 3))
    fig, ax = plt.subplots(figsize=figsize, dpi=300)

    point_factor = config.get('point_factor', 3)
    sc = ax.scatter(plot_df['Enrichment_factor'], plot_df['log10p'],
                    s=plot_df['Gene_count'] * point_factor,
                    c=plot_df['Q-value'], cmap='Reds', alpha=0.8,
                    edgecolors='black', linewidth=0.5, zorder=1)

    try:
        from adjustText import adjust_text
        has_adjustText = True
    except ImportError:
        has_adjustText = False
        print("  adjustText 未安装，建议安装: pip install adjustText")

    texts = []
    for _, row in plot_df.iterrows():
        term = row['Term']
        if len(term) > 40:
            term = term[:37] + '...'
        x = row['Enrichment_factor']
        y = row['log10p']
        t = ax.text(x, y, term, fontsize=6, fontname='Arial', alpha=0.8, zorder=2)
        texts.append(t)

    if has_adjustText and len(texts) > 1:
        expand_pts = config.get('expand_points', (2.5, 2.5))
        expand_txt = config.get('expand_text', (1.5, 1.5))
        adjust_text(texts,
                    only_move={'points':'xy', 'text':'xy'},
                    lim=500,
                    expand_points=expand_pts,
                    expand_text=expand_txt,
                    arrowprops=dict(arrowstyle='-', color='gray', lw=0.5, alpha=0.3),
                    ha='center', va='center')
    elif not has_adjustText and len(texts) > 1:
        for t in texts:
            t.set_fontsize(5)

    font_label = config.get('font_size_label', 8)
    font_title = config.get('font_size_title', 10)
    font_tick = config.get('font_size_tick', 6)
    ax.set_xlabel('Enrichment factor (Odds Ratio)', fontsize=font_label, fontname='Arial')
    ax.set_ylabel(r'$-\log_{10} \mathrm{(FDR\text{-}corrected\ p\text{-}value)}$',
                  fontsize=font_label, fontname='Arial')
    title_prefix = config.get('title_prefix', '')
    # 在标题中加入选择信息
    if choice_label != 'all':
        title_suffix = f" ({choice_label} genes)"
    else:
        title_suffix = " (all significant)"
    ax.set_title(f'{title_prefix}{library_name} Pathway Enrichment{title_suffix}',
                 fontsize=font_title, fontname='Arial', fontweight='normal')
    ax.axhline(y=-np.log10(0.05), color='gray', linestyle='--', alpha=0.5)

    x_lim = config.get('x_lim')
    if x_lim is not None:
        ax.set_xlim(x_lim)
    y_lim = config.get('y_lim')
    if y_lim is not None:
        ax.set_ylim(y_lim)

    for tick in ax.get_xticklabels():
        tick.set_fontname('Times New Roman')
        tick.set_fontsize(font_tick)
    for tick in ax.get_yticklabels():
        tick.set_fontname('Times New Roman')
        tick.set_fontsize(font_tick)

    cbar = plt.colorbar(sc, ax=ax)
    cbar.set_label('FDR-corrected p-value', fontsize=font_label, fontname='Arial')
    cbar.ax.tick_params(labelsize=font_tick)
    for label in cbar.ax.get_yticklabels():
        label.set_fontname('Times New Roman')
        label.set_fontsize(font_tick)

    plt.tight_layout()
    safe_name = library_name.replace(' ', '_')
    # 文件名加入 choice_label 以区分
    if choice_label != 'all':
        fname_suffix = f"_{choice_label}"
    else:
        fname_suffix = ""
    plt.savefig(os.path.join(output_dir, f'Enrichment_{safe_name}{fname_suffix}.pdf'), bbox_inches='tight')
    plt.savefig(os.path.join(output_dir, f'Enrichment_{safe_name}{fname_suffix}.png'), bbox_inches='tight')
    plt.close()
    print(f"  {library_name}: 散点图已保存 (Enrichment_{safe_name}{fname_suffix}.pdf/png)")

    # 保存完整富集结果，文件名也区分
    res_df.to_csv(os.path.join(output_dir, f'Enrichment_results_{safe_name}{fname_suffix}.csv'), index=False)
    print(f"  {library_name}: 结果表已保存 (Enrichment_results_{safe_name}{fname_suffix}.csv)")

# ============================================================================
# 主程序
# ============================================================================
def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    print(f"输出目录: {OUTPUT_DIR}")
    print(f"富集选择: {ENRICHMENT_CHOICE}")

    if not os.path.exists(INPUT_CSV):
        print(f"错误: 输入文件不存在: {INPUT_CSV}")
        return
    df_input = pd.read_csv(INPUT_CSV)
    print(f"读取输入文件: {INPUT_CSV}, 共 {len(df_input)} 行")

    if 'Gene' not in df_input.columns:
        print("错误: 输入 CSV 中缺少 'Gene' 列")
        return

    # 根据 ENRICHMENT_CHOICE 筛选数据
    if ENRICHMENT_CHOICE == 'up':
        if 'Significant' in df_input.columns:
            sig_df = df_input[df_input['Significant'] == 'Upregulated']
            choice_label = 'upregulated'
        else:
            print("错误: 缺少 'Significant' 列，无法筛选上调位点")
            return
    elif ENRICHMENT_CHOICE == 'down':
        if 'Significant' in df_input.columns:
            sig_df = df_input[df_input['Significant'] == 'Downregulated']
            choice_label = 'downregulated'
        else:
            print("错误: 缺少 'Significant' 列，无法筛选下调位点")
            return
    else:  # 'all'
        if 'Significant' in df_input.columns:
            sig_df = df_input[df_input['Significant'] != 'Not Significant']
            choice_label = 'all'
        else:
            sig_df = df_input
            choice_label = 'all'
            print("未找到 'Significant' 列，使用全部基因")

    print(f"筛选后位点数: {len(sig_df)}")

    gene_list = sig_df['Gene'].dropna().unique().tolist()
    if len(gene_list) < 5:
        print(f"基因数不足 ({len(gene_list)})，跳过富集分析")
        return
    gene_upper = [g.upper() for g in gene_list if isinstance(g, str)]
    print(f"用于分析的基因数量: {len(gene_upper)}")
    print(f"前5个基因: {gene_upper[:5]}")

    BACKGROUND = 20000

    for lib_name, gmt_path in GMT_FILES.items():
        print(f"\n处理 {lib_name} ...")
        if not os.path.exists(gmt_path):
            print(f"  GMT 文件不存在: {gmt_path}，跳过")
            continue

        config = LIBRARY_CONFIGS.get(lib_name, DEFAULT_CONFIG).copy()
        res_df = run_enrichment(gene_upper, gmt_path, background=BACKGROUND, p_cutoff=0.05)
        if res_df.empty:
            print(f"  {lib_name}: 未产生显著富集通路 (Q<0.05)")
            continue

        plot_enrichment_scatter(res_df, lib_name, config, OUTPUT_DIR, choice_label)

    print("\n所有分析完成！")

if __name__ == "__main__":
    main()