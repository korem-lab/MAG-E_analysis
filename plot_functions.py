import os
import pandas as pd
import seaborn as sns
import numpy as np
from itertools import product
from matplotlib import pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import Rectangle
import statsmodels.api as sm
from scipy.stats import wilcoxon
plt.rcParams['figure.figsize'] = (2.5,2.5)

PALETTE_KEY = [
    'MaxBin2', 'DAS(MaxBin2-METABAT2-CONCOCT)', 
    'DAS(COMEBin-SemiBin2-METABAT2)', 'VAMB', 'CONCOCT', 'METABAT2', 'SemiBin2', 'COMEBin',
    'multi-sample-all', 'multi-sample-mash', 'single-sample', 'All', 'Prophage', 'Shared'
]
PALETTE = sns.color_palette('Set3', len(PALETTE_KEY))
PALETTE_DICT = dict(zip(PALETTE_KEY, PALETTE))
PALETTE_DICT['multi-sample-all'] = sns.color_palette('Set2', 3)[0]
PALETTE_DICT['multi-sample-mash'] = sns.color_palette('Set2', 3)[1]
PALETTE_DICT['single-sample'] = sns.color_palette('Set2', 3)[2]

MARKER=['o', 'X', 'v', 's', '^']
MARKER_KEY=['multi-sample-all', 'multi-sample-mash', 'single-sample', 'megahit', 'metaspades']
MARKER_DICT=dict(zip(MARKER_KEY, MARKER))

def plot_alpha_diversity(alpha_div, diff=False):
    if diff:
        catord = ['cami', 'cmbn']
        alpha_div.index = alpha_div['sample'].apply(lambda x: x.split('_')[1])
        real_alpha_div = alpha_div[alpha_div.tool=='real'].sort_index()
        cami_alpha_div = alpha_div[alpha_div.tool=='cami'].sort_index()
        cmbn_alpha_div = alpha_div[alpha_div.tool=='cmbn'].sort_index()
        cami_alpha_div['alpha_diff'] = abs(real_alpha_div.ent - cami_alpha_div.ent)
        cmbn_alpha_div['alpha_diff'] = abs(real_alpha_div.ent - cmbn_alpha_div.ent)
        plot_df = pd.concat([cami_alpha_div, cmbn_alpha_div])
        ax = sns.boxplot(x=plot_df.tool, y=plot_df.alpha_diff, palette='coolwarm', showfliers=False, order=catord)
        ax = sns.stripplot(x=plot_df.tool, y=plot_df.alpha_diff, ax=ax, color='black', dodge=True, size=1, order=catord, alpha=0.3)
        ax.set_xticklabels(['RealvCAMISIM','RealvMAG-E'])
        ax.set_ylabel('Shannon alpha absolute diff')
        ax.set_xlabel('Source')
        res=wilcoxon(plot_df[plot_df.tool == 'cami'].alpha_diff, plot_df[plot_df.tool == 'cmbn'].alpha_diff, alternative='two-sided')
        print('CAMI>MAG-E', res)
        return ax
    else:
        catord = ['real', 'cami', 'cmbn']
        colors = sns.color_palette("Set2", n_colors=3)
        colors[1], colors[2] = colors[2], colors[1] # green, blue, red
        ax = sns.boxplot(x=alpha_div.tool, y=alpha_div.ent, palette=colors, showfliers=False, order=catord)
        res=wilcoxon(alpha_div[alpha_div.tool == 'real'].ent, alpha_div[alpha_div.tool == 'cami'].ent, alternative='two-sided')
        print('Rr>CAMI.', res)
        res=wilcoxon(alpha_div[alpha_div.tool == 'real'].ent, alpha_div[alpha_div.tool == 'cmbn'].ent, alternative='two-sided')
        print('R>MAG-E.', res)
        res=wilcoxon(alpha_div[alpha_div.tool == 'cmbn'].ent, alpha_div[alpha_div.tool == 'cami'].ent, alternative='two-sided')
        print('MAG-E>CAMI.', res)
        
        ax = sns.stripplot(x=alpha_div.tool, y=alpha_div.ent, ax=ax, color='black', dodge=True, size=1, order=catord, alpha=0.3)
        ax.set_xticklabels(['Real','CAMISIM','Binsight'])
        ax.set_ylabel('Alpha-diversity (Entropy)')
        ax.set_xlabel('Source')
        return ax
    
def plot_real_vs_sim_bray_curtis_boxplots(camisim_distances, combine_distances):
    # both are square
    catord = ['CAMISIM', 'ComBinE']
    camisim_distances= pd.DataFrame(np.diag(camisim_distances.values), index=camisim_distances.index, columns=['bc_dist'])
    camisim_distances['tool'] = 'CAMISIM'
    combine_distances= pd.DataFrame(np.diag(combine_distances.values), index=combine_distances.index, columns=['bc_dist'])
    combine_distances['tool'] = 'ComBinE'
    assert combine_distances.shape[0] == camisim_distances.shape[0]
    plot_df = pd.concat([camisim_distances, combine_distances])
    colors = sns.color_palette("Set2", n_colors=3)
    colors = colors[1:][::-1] # skip green and switch
    ax = sns.boxplot(x=plot_df.tool, y=plot_df.bc_dist, palette=colors, showfliers=False, order=catord)
    ax=sns.stripplot(x=plot_df.tool, y=plot_df.bc_dist, ax=ax, color='black', dodge=True,size=1,order=catord, alpha=0.3)
    res=wilcoxon(plot_df[plot_df.tool == 'CAMISIM'].bc_dist, plot_df[plot_df.tool == 'ComBinE'].bc_dist, alternative='two-sided')
    print('CAMI > MAG-E', res)
    ax.set_xticklabels(['CAMISIM','Binsight'])
    ax.set_ylabel('Beta-diversity (Bray-Curtis)')
    ax.set_xlabel('Simulator')
    return ax

# FigS1 Binsight vs CAMISIM mash beta-diversity
def plot_real_vs_sim_mash_boxplots(combine_distances, camisim_distances):
    # both should have same number of distances
    catord = ['CAMISIM', 'ComBinE']
    assert combine_distances.shape[0] == camisim_distances.shape[0]
    combine_distances['tool'] = 'ComBinE'
    camisim_distances['tool'] = 'CAMISIM'
    combine_distances.rename({'cmbn':'sim'},axis=1,inplace=True)
    camisim_distances.rename({'cami':'sim'},axis=1,inplace=True)
    plot_df = pd.concat([combine_distances, camisim_distances])
    plot_df = plot_df[plot_df.apply(lambda x: str(x['real']).split('_')[1] in str(x['sim']), axis=1)]
    colors = sns.color_palette("Set2", n_colors=3)
    colors = colors[1:][::-1] # skip green and switch
    ax = sns.boxplot(x=plot_df.tool, y=plot_df.dist, palette='coolwarm', showfliers=False, order=catord)
    ax=sns.stripplot(x=plot_df.tool, y=plot_df.dist, ax=ax, color='black', dodge=True,size=1, order=catord, alpha=0.3)
    res=wilcoxon(plot_df[plot_df.tool == 'CAMISIM'].dist, plot_df[plot_df.tool == 'ComBinE'].dist, alternative='two-sided')
    print('CAMI > MAG-E', res)
    ax.set_xticklabels(['CAMISIM','Binsight'])
    ax.set_ylabel('Beta-diversity (MASH Distance)')
    ax.set_xlabel('Simulator')
    return ax

def plot_bray_curtis_distance_as_scatterplot(real_dists, cami_dists, cmbn_dists):
    assert (real_dists.shape == cami_dists.shape) and (cmbn_dists.shape == cami_dists.shape)

    # flatten each df
    def flatten(x, name):
        idx = np.repeat(x.index.values,len(x))
        cols = np.tile(x.columns.values,len(x))
        return pd.DataFrame({name:idx, f'{name}.1':cols, 'dist':x.values.flatten()})
    
    real_dists= flatten(real_dists, 'real')
    cami_dists= flatten(cami_dists, 'cami')
    cmbn_dists= flatten(cmbn_dists, 'cmbn')
    # remove self-matches
    real_dists = real_dists[real_dists['real'] != real_dists['real.1']]
    cmbn_dists = cmbn_dists[cmbn_dists['cmbn'] != cmbn_dists['cmbn.1']]
    cami_dists = cami_dists[cami_dists['cami'] != cami_dists['cami.1']]

    key_gen = lambda x, y, z: x[y].replace(f'{y}_','') + '-' + x[z].replace(f'{y}_','')
    real_dists['key'] = real_dists.apply(lambda x: key_gen(x, 'real', 'real.1'), axis=1)
    real_dists.index = real_dists.key

    cmbn_dists['key'] = cmbn_dists.apply(lambda x: key_gen(x, 'cmbn', 'cmbn.1'), axis=1)
    cmbn_dists.index = cmbn_dists.key
    cmbn_dists = cmbn_dists.loc[real_dists.key]

    cami_dists['key'] = cami_dists.apply(lambda x: key_gen(x, 'cami', 'cami.1'), axis=1)
    cami_dists.index = cami_dists.key
    cami_dists = cami_dists.loc[real_dists.key]

    # add y-axis (real) dists to cmbn/cami dists
    cmbn_dists['real_dist'] = real_dists.dist
    cmbn_dists['tool'] = 'cmbn'
    cami_dists['real_dist'] = real_dists.dist
    cami_dists['tool'] = 'cami'
    plot_df = pd.concat([cmbn_dists, cami_dists])

    # mash produces the complete symmetric distance matrix, so reduce to triangle 
    plot_df['sortkey'] = plot_df.key.apply(lambda x: min(x.split('-')) + '-' + max(x.split('-')))
    plot_df = plot_df.groupby(['tool','sortkey'],group_keys=False).apply(lambda x: x.iloc[0]).reset_index(drop=True)
    colors = sns.color_palette('Set2',n_colors=3) 
    colors = colors[1:][::-1]
    ax=sns.scatterplot(x=plot_df.real_dist, y=plot_df.dist, hue=plot_df.tool,s=1, alpha=0.2,palette=colors,legend=False)
    ax.set_ylabel('Simulation Distance (Bray-Curtis)')
    ax.set_xlabel('Real Distance (Bray-Curtis)')

    lims = [
        min(min(plot_df.real_dist), min(plot_df.dist)),
        max(max(plot_df.real_dist), max(plot_df.dist)),
    ]

    stats = pd.DataFrame(columns = ['tool', 'slope', 'intercept', 'rsquared', 'pval'])
    for g, gdf in plot_df.groupby(['tool']):
        X = sm.add_constant(gdf.real_dist)
        model = sm.OLS(gdf.dist, X).fit()
        x_fit = np.linspace(gdf.real_dist.min(), gdf.real_dist.max(), 100)
        X_fit = sm.add_constant(x_fit)
        y_fit = model.predict(X_fit)
        pred = model.get_prediction(X_fit)
        ci = pred.conf_int(alpha=0.05)
        lower, upper = ci[:,0], ci[:,1]
        print(g[0])
        plt.plot(x_fit, y_fit, label=f'{"CAMISIM" if g[0] == "CAMISIM" else "Binsight"} (r2={model.rsquared:.2f}, p={model.pvalues[1]})')
        plt.fill_between(x_fit, lower, upper, alpha=0.1)
        stats.loc[len(stats)] = ["CAMISIM" if g[0] == "CAMISIM" else "Binsight", model.params[1], model.params[0], model.rsquared, model.pvalues[1]]
    print(stats.to_string())
    plt.plot(lims, lims, 'k--', alpha=0.8)
    plt.legend()
    return stats, ax

# FigS2
def plot_mash_distance_as_scatterplot(real_distances, combine_distances, camisim_distances):
    assert (real_distances.shape[0] == combine_distances.shape[0]) and (combine_distances.shape[0] == camisim_distances.shape[0])

    # remove self-matches
    real_distances = real_distances[real_distances['real'] != real_distances['real.1']]
    combine_distances = combine_distances[combine_distances['cmbn'] != combine_distances['cmbn.1']]
    camisim_distances = camisim_distances[camisim_distances['cami'] != camisim_distances['cami.1']]

    # make common keys
    key_gen = lambda x, y, z: x[y].replace(f'{y}_','') + '-' + x[z].replace(f'{y}_','')
    real_distances['key'] = real_distances.apply(lambda x: key_gen(x, 'real', 'real.1'), axis=1)
    real_distances.index = real_distances.key

    combine_distances['key'] = combine_distances.apply(lambda x: key_gen(x, 'cmbn', 'cmbn.1'), axis=1)
    combine_distances.index = combine_distances.key
    combine_distances = combine_distances.loc[real_distances.key]

    camisim_distances['key'] = camisim_distances.apply(lambda x: key_gen(x, 'cami', 'cami.1'), axis=1)
    camisim_distances.index = camisim_distances.key
    camisim_distances = camisim_distances.loc[real_distances.key]

    # add y-axis (real) distances to combine/camisim distances
    combine_distances['real_dist'] = real_distances.dist
    combine_distances['tool'] = 'ComBinE'
    camisim_distances['real_dist'] = real_distances.dist
    camisim_distances['tool'] = 'CAMISIM'
    plot_df = pd.concat([combine_distances, camisim_distances])

    # mash produces the complete symmetric distance matrix, so reduce to triangle 
    plot_df['sortkey'] = plot_df.key.apply(lambda x: min(x.split('-')) + '-' + max(x.split('-')))
    plot_df = plot_df.groupby(['tool','sortkey'],group_keys=False).apply(lambda x: x.iloc[0]).reset_index(drop=True)
    colors = sns.color_palette('Set2',n_colors=3) 
    colors = colors[1:][::-1]
    ax=sns.scatterplot(x=plot_df.real_dist, y=plot_df.dist, hue=plot_df.tool,s=1, alpha=0.2,palette=colors, legend=False)
    ax.set_xlabel('Simulation Distance (MASH)')
    ax.set_ylabel('Real Distance (MASH)')

    lims = [
        min(min(plot_df.real_dist), min(plot_df.dist)),
        max(max(plot_df.real_dist), max(plot_df.dist)),
    ]

    stats = pd.DataFrame(columns = ['tool', 'slope', 'intercept', 'rsquared', 'pval'])
    for g, gdf in plot_df.groupby(['tool']):
        X = sm.add_constant(gdf.real_dist)
        model = sm.OLS(gdf.dist, X).fit()
        x_fit = np.linspace(gdf.real_dist.min(), gdf.real_dist.max(), 100)
        X_fit = sm.add_constant(x_fit)
        y_fit = model.predict(X_fit)
        pred = model.get_prediction(X_fit)
        ci = pred.conf_int(alpha=0.05)
        lower, upper = ci[:,0], ci[:,1]
        plt.plot(x_fit, y_fit, label=f'{g[0]} (r2={model.rsquared:.2f}, p={model.pvalues[1]:.2f})')
        plt.fill_between(x_fit, lower, upper, alpha=0.1)
        stats.loc[len(stats)] = [g[0], model.params[1], model.params[0], model.rsquared, model.pvalues[1]]
    print(stats)
    plt.plot(lims, lims, 'k--', alpha=0.8)
    plt.legend()
    return stats, ax

def plot_pipeline_performance_model(emmeans, by, y_name, order):
    
    # filter emmeans
    emmeans = emmeans.loc[emmeans.binner.isin(order),:]
    if by=='assembler':
        strip_hue = 'binner'
        strip_style = 'binning_mode'
        hue_order=order
        order = ['megahit', 'metaspades']
    elif by=='binner':
        strip_hue = 'binning_mode'
        hue_order=['single-sample', 'multi-sample-mash', 'multi-sample-all']
        strip_style = 'assembler'
    elif by=='binning_mode':
        strip_hue = 'binner'
        hue_order=order
        strip_style = 'assembler'
        order=['single-sample', 'multi-sample-mash', 'multi-sample-all']
    else:
        Exception('not valid by')
    ax = None
    for i, cat in enumerate(sorted(emmeans[strip_style].unique())):
        print('marker', cat, MARKER_DICT[cat])
        ax=sns.swarmplot(
            x=emmeans[emmeans[strip_style]==cat][by], 
            y=emmeans[emmeans[strip_style]==cat].emmean, 
            hue=emmeans[emmeans[strip_style]==cat][strip_hue], 
            order=order,
            hue_order=hue_order,
            palette=PALETTE_DICT,
            ax=ax,
            marker=MARKER_DICT[cat],dodge=True,
            s=4.5, linewidth=0.5, edgecolor='black',
            legend=True if i == 0 else False
        )
    ax.set_xlabel('Binners' if by =='binner' else 'Binning Mode' if by =='binning_mode' else 'Assembler')
    ax.set_ylabel(y_name)
    return ax

def plot_pipeline_performance_data(scores, metric, order):
    fig, ax = plt.subplots(figsize=(8, 2))
    scores = scores[scores.metric == metric]
    if metric == 'cov_pr':
        scores.value = 1-scores.value
    scores['pipeline'] = scores.apply(
        lambda x: f'{x.assembler}-{x.binning_mode}', axis=1
    )
    scores = scores.sort_values(by='pipeline')
    ax=sns.boxplot(
        x=scores.pipeline, y=scores.value, showfliers=False, hue=scores.binner,
        ax=ax, palette=PALETTE_DICT, hue_order=order
    )
    return ax

def plot_Fscore_by_percentile(cp_metrics, prprty, as_percentile=False, hue=None):
    cp_metrics = cp_metrics[cp_metrics.property == prprty]
    if hue == 'binner':
        order = ['SemiBin2', 'METABAT2', 'COMEBin']
    elif hue == 'binning_mode':
        order = ['single-sample', 'multi-sample-mash', 'multi-sample-all']
    if as_percentile:
        print('auc',cp_metrics.groupby(hue).value.sum())
        ax = sns.lineplot(x=cp_metrics['pctl'], y=cp_metrics['value'], hue=cp_metrics[hue], hue_order=order, palette=PALETTE_DICT,errorbar='sd')
    else:
        ax = sns.lineplot(x=cp_metrics['invpctl'], y=cp_metrics['value'],hue=cp_metrics[hue], palette=PALETTE_DICT)
    ax.set_xlabel(prprty.split('_raw')[0])
    ax.set_ylabel('Recall (bp)')
    print(' - '.join(f'{p}:{cp_metrics[cp_metrics.pctl==p].iloc[0].invpctl}' for p in [0,20,40, 60, 80, 99]))
    return ax

def plot_shared_and_mobile(cp_metrics, cats='binner', binner=None):
    hue_order = ['All', 'Prophage', 'Shared']
    bin_order = ['METABAT2', 'SemiBin2', 'COMEBin']
    bm_order = ['multi-sample-all', 'multi-sample-mash', 'single-sample']
    if cats == 'binner':
        ax=sns.boxplot(
            x=cp_metrics.binner, y=cp_metrics.value, hue=cp_metrics.grp, 
            showfliers=False, palette=PALETTE_DICT, order=bin_order, hue_order=hue_order
        )
        ax.set_title('mobileome')
    elif cats == 'binning_mode':
        ax=sns.boxplot(
            x=cp_metrics.grp, y=cp_metrics.value, hue=cp_metrics.binning_mode,
            showfliers=False, palette=PALETTE_DICT, order=hue_order, hue_order=bm_order
        )
        ax.set_title(binner)
    return ax

def plot_checkM2_vs_metrics_model(emmeans, y_name, gunc):
    ax = None
    def translate_to_x(df):
            mimag = df.checkM2_MIMAG.apply(lambda x: 0 if x == 'LQ' else 3.1 if x == 'MQ' else 6.2)
            hue = df.binner.apply(
                lambda x: -1.1 if x == 'VAMB' else -.55 if x == 'CONCOCT' else \
                0 if x == 'METABAT2' else .55 if x == 'SemiBin2' else 1.1 if x == 'COMEBin' else -100
            )
            asm = df.assembler.apply(lambda x: -0.13 if x == 'megahit' else 0.13 if x == 'metaspades' else 100)
            return mimag + hue + asm
    if gunc:
        emmeans = emmeans[emmeans.grp == 'GUNC']
    else:
        emmeans = emmeans[emmeans.grp == 'All']
    for i, cat in enumerate(sorted(emmeans['binning_mode'].unique())):
        print('marker', cat, MARKER_DICT[cat])
        ax=sns.scatterplot(
            x=translate_to_x(emmeans[emmeans['binning_mode']==cat]), 
            y=emmeans[emmeans['binning_mode']==cat].emmean, 
            hue=emmeans[emmeans['binning_mode']==cat]['binner'], 
            hue_order=['VAMB', 'CONCOCT', 'METABAT2', 'SemiBin2', 'COMEBin'],
            palette=PALETTE_DICT,
            ax=ax,
            marker=MARKER_DICT[cat],# dodge=True,
            s=15, linewidth=0.5, edgecolor='black',
            legend=True if i == 0 else False
        )
    ax.set_xlabel('MIMAG')
    ax.set_ylabel(y_name)
    return ax

def parse_genome_measurement_files(score, min_cov, metric=None, isolate_only=True):
    if metric:
        score = score[score.metric == metric] 
    # filter for genomes above min coverage
    score['genome_coverage'] = (score['genome_n_reads'] * 250) / score.genome_length
    score = score[score.genome_coverage >= min_cov]
    if isolate_only:
        score = score[score.is_isolate]
    score = score.reset_index(drop=True)
    return score

def plot_isolate_v_MAG_per_pipeline(score):
    plot_df = score.groupby(['is_isolate', 'binning_mode', 'binner', 'assembler'])['value'].mean().reset_index()
    plot_df['genome_type'] = plot_df.is_isolate.apply(lambda x: 'Isolate' if x else 'MAG')
    plot_df.sort_values(by=['binning_mode', 'binner', 'assembler'], inplace=True)
    colors = sns.color_palette("Set2", n_colors=2)
    print(plot_df.genome_type.value_counts())
    ax=sns.boxplot(x=plot_df.genome_type, y=plot_df.value, showfliers=False, palette=colors, order=['MAG', 'Isolate'])
    ax.set_ylim(0,1)
    ax=sns.stripplot(x=plot_df.genome_type, y=plot_df.value, ax=ax, color='black', dodge=True,s=3)
    ax.set_xlabel('Genome type')
    ax.set_ylabel('F-score (bp)')
    return ax

def plot_checkM2_scatter(score, binning_mode, metric, gunc=False, binner=None, assembler=None):
    score = parse_genome_measurement_files(score, 2.5)
    score = score[score.binning_mode == binning_mode]
    score = score[score.metric != 'cov_fs'] # just precision and recall
    if gunc:
        score = score[score.GUNC_isPass == True]
    # set aux value to 1-pr if x is recall or recall if x is 1-precision
    def swap_pair(grp):
        assert len(grp) == 2
        grp['aux_value'] = grp['value'].iloc[::-1].values
        return grp
    score['value'] = score.apply(lambda x: 1-x.value if x.metric == 'cov_pr' else x.value, axis=1)
    score = score.groupby(['binner', 'assembler', 'genome','sample'], group_keys=False).apply(swap_pair)
    score = score[score.metric == metric]
    if metric == 'cov_rc':
        ax=sns.scatterplot(x=score.value, y=score.checkM2_completeness,hue=score.aux_value, s=2)
        ax.plot([0,1], [0,100], color='black', linestyle='--')
    elif metric == 'cov_pr':
        p = 'flare_r'
        ax=sns.scatterplot(x=score.value, y=score.checkM2_contamination,hue=score.aux_value, palette=p, s=2)
        ax.plot([0,1], [0,100], color='black', linestyle='--')
    ax.set_xlabel('Recall (bp)' if metric == 'cov_rc' else '1-Precision (bp)')
    ax.set_ylabel('Completeness' if metric == 'cov_rc' else 'Contamination')

    handles, labels = ax.get_legend_handles_labels()
    if handles:
        ax.legend(handles, labels, title='1-P' if metric=='cov_rc' else 'R', loc='best', fontsize=8)
    return ax

def get_group_bbox(axes_group, fig, pad=0.01):
    bboxes = [ax.get_position() for ax in np.array(axes_group).flat]
    x0 = min(b.x0 for b in bboxes) - pad
    y0 = min(b.y0 for b in bboxes) - pad
    x1 = max(b.x1 for b in bboxes) + pad
    y1 = max(b.y1 for b in bboxes) + pad
    return x0, y0, x1 - x0, y1 - y0

def draw_group_box(
        g, row_start, col_start, nrows, ncols, label,
        color="black", lw=1, pad=0.0, fontsize=10, 
        xshift=0, yshift=0, add_w=0, add_h=0, texty=0
    ):
    group = g.axes[row_start:row_start+nrows, col_start:col_start+ncols]
    x0, y0, w, h = get_group_bbox(group, g.figure, pad=pad)
    w += add_w
    h += add_h
    x0 += xshift
    y0 += yshift

    rect = mpatches.FancyBboxPatch(
        (x0, y0), w, h,
        boxstyle="round,pad=0.005",
        linewidth=lw,
        edgecolor=color,
        facecolor="none",
        transform=g.figure.transFigure,
        clip_on=False,
        zorder=10,
    )
    g.figure.add_artist(rect)

    g.figure.text(
        x0 + w / 2, y0 + h - texty,
        label,
        ha="center", va="bottom",
        fontsize=fontsize, color=color, fontweight="bold",
        transform=g.figure.transFigure,
        zorder=11,
    )

def plot_checkM2_scatter_grid(
        score, binning_mode,
        file_name=None, gunc=False,checkM_colored=False, binners=None,r2_data=None,
        xshift=0, yshift=0, add_w=0, add_h=0, texty=0):
    if binners:
        binners = sorted(binners)
    score = parse_genome_measurement_files(score, 2.5)
    score = score[score.binning_mode == binning_mode]
    score = score[score.binner.isin(binners)]
    score = score[score.metric != 'cov_fs'] # just precision and recall
    score_gunc = score[score.GUNC_isPass == True]
    score['value'] = score.apply(lambda x: 1-x.value if x.metric == 'cov_pr' else x.value, axis=1) # switch precision to 1 - precision (contamination) 
    score_gunc['value'] = score_gunc.apply(lambda x: 1-x.value if x.metric == 'cov_pr' else x.value, axis=1) # switch precision to 1 - precision (contamination) 
    def swap_pair(grp):
        assert len(grp) == 2
        grp['aux_value'] = grp['value'].iloc[::-1].values
        return grp
    score = score.groupby(['binner', 'assembler', 'genome','sample'], group_keys=False).apply(swap_pair)
    score['gunc'] = False
    score_gunc = score_gunc.groupby(['binner', 'assembler', 'genome','sample'], group_keys=False).apply(swap_pair)
    score_gunc['gunc'] = True
    score = pd.concat([score, score_gunc])
    score=score.sort_values(['binner', 'gunc'])
    r2 = pd.read_csv(r2_data)
    # make custom grid order
    def facet_col(row):
        if row['assembler'] == 'megahit':
            return 0 if row['metric'] == 'cov_rc' else 1
        else:
            return 2 if row['metric'] == 'cov_rc' else 3
    score['facet_col'] = score.apply(facet_col, axis=1)
    score['facet_row'] = score.apply(lambda x: f'{x.binner}-{x.gunc}', axis=1)

    def custom_scatter(data, color):
        col = data['facet_col'].iloc[0]  # all rows in this facet have same col
        if col in [0,2]:  # first column per assembler → recall vs completeness
            x = data[data.metric == 'cov_rc'].value
            y = data[data.metric == 'cov_rc'].checkM2_completeness
            p='flare'
            if not checkM_colored:
                h = data[data.metric == 'cov_rc'].aux_value
            else:
                h = data[data.metric == 'cov_rc'].checkM2_contamination
        else:             # second column per assembler → precision vs contamination
            x = data[data.metric == 'cov_pr'].value
            y = data[data.metric == 'cov_pr'].checkM2_contamination
            p='flare_r'
            if not checkM_colored:
                h = data[data.metric == 'cov_pr'].aux_value
            else:
                h = data[data.metric == 'cov_pr'].checkM2_completeness
        sns.scatterplot(x=x, y=y,hue=h,s=3,palette=p)

    g = sns.FacetGrid(
        score,row='facet_row',col='facet_col',
        margin_titles=True,sharex=False,sharey=False,height=3,
    )
    g.map_dataframe(custom_scatter)
    plot_labels = {
        0: "MAG-E recall vs. CheckM2 completeness",
        1: "MAG-E 1 - Precision vs. CheckM2 conamination",
        2: "MAG-E recall vs. CheckM2 completeness",
        3: "MAG-E 1 - Precision vs. CheckM2 contamination"
    }
    for i, ax_col in enumerate(g.axes.T):  # g.axes is 2D: rows x cols
        for j, ax in enumerate(ax_col):     # loop over rows
            ax.set_xlabel(plot_labels[i].split(" vs. ")[0])
            ax.set_ylabel(plot_labels[i].split(" vs. ")[1])
            ax.set_xlim(0,1)
            if i % 2 == 0:
                ax.set_ylim(0,100)
            else:
                ax.set_ylim(0,125)
    def leg_label(i):
        if checkM_colored:
            if i % 2 == 1:
                return 'Cmp'
            else:
                return 'Cnt'
        else:
            if i % 2 == 1:
                return 'Rc'
            else:
                return '1-Pr'
    alpha = [chr((ord('a')+i)) for i in range(26)]
    alpha = alpha + list(x+y for x,y in product(alpha,alpha))
    for i, ax_col in enumerate(g.axes.T):  # g.axes is 2D: rows x cols
        for j, ax in enumerate(ax_col):     # loop over rows
            handles, labels = ax.get_legend_handles_labels()
            if handles:
                f_col, f_row =g.col_names[i],g.row_names[j]
                ax.legend(handles, labels, title=leg_label(i), loc='best', fontsize=8)
                ax.xaxis.labelpad = 2
                ax.plot([0,1], [0,100], color='black',linestyle='--')
                bbox = ax.get_position()

                if i % 2 == 0 and (i == 0 or i == 3):
                    p = 2*i + j

                g.figure.text(
                    bbox.x0-0.045,
                    bbox.y1-0.004,
                    alpha[((j // 2) * 2 + (i // 2)) * 4 + (j % 2) * 2 + (i % 2)],
                    fontsize=14
                )
                asm = 'megahit' if int(f_col) < 2 else 'metaspades'
                metric = 'cov_rc' if int(f_col) % 2 == 0 else 'cov_pr'
                binner, gunc = f_row.split('-')
                gunc = True if gunc == 'True' else False
                rsq = r2.loc[(r2.assembler == asm)&(r2.metric==metric)&(r2.binner==binner)&(r2.GUNC_applied==gunc)&(r2.bmode==binning_mode),:].R2_marginal.iloc[0]
                if i % 2 == 0:
                    x_r2 = 0.50
                    y_r2 = 0.1
                else:
                    x_r2 = 0.66
                    y_r2 = 0.9
                ax.text(x_r2, y_r2, f'R\u00B2={rsq:.2f}', transform=ax.transAxes, ha='right', va='center',fontsize=10)
    g.set_titles(row_template="", col_template="")

    def quartet_label(row, col):
        return ' '.join(
            [
                'MEGAHIT' if (col // 2) == 0 else 'metaSPAdes', 
                binners[row//2],
                binning_mode
            ]
        )
    draw_group_box(g, row_start=0, col_start=0, nrows=2, ncols=2, label=quartet_label(0,0),xshift=xshift,yshift=yshift,add_h=add_h,add_w=add_w,texty=texty)
    draw_group_box(g, row_start=0, col_start=2, nrows=2, ncols=2, label=quartet_label(0,2),xshift=xshift,yshift=yshift,add_h=add_h,add_w=add_w,texty=texty)
    draw_group_box(g, row_start=2, col_start=0, nrows=2, ncols=2, label=quartet_label(2,0),xshift=xshift,yshift=yshift,add_h=add_h,add_w=add_w,texty=texty)
    draw_group_box(g, row_start=2, col_start=2, nrows=2, ncols=2, label=quartet_label(2,2),xshift=xshift,yshift=yshift,add_h=add_h,add_w=add_w,texty=texty)
    draw_group_box(g, row_start=4, col_start=0, nrows=2, ncols=2, label=quartet_label(4,0),xshift=xshift,yshift=yshift,add_h=add_h,add_w=add_w,texty=texty)
    draw_group_box(g, row_start=4, col_start=2, nrows=2, ncols=2, label=quartet_label(4,2),xshift=xshift,yshift=yshift,add_h=add_h,add_w=add_w,texty=texty)

    if file_name:
        plt.tight_layout()
        plt.savefig(file_name)

def plot_unlabelled_version(ax, name, tight_layout=True,show=False,ugap=0,lgap=0, ylower=None, yupper=None, xupper=None, xlower=None,remove_top_tick=False, n_ticks=None, xticks=None):
    # first save a fully labeled png version
    if show:
        plt.show()
        return
    if n_ticks:
        from matplotlib.ticker import MaxNLocator
        ax.set_ylim(ylower, yupper)
        ax.xaxis.set_major_locator(MaxNLocator(n_ticks, prune=None))
        ax.yaxis.set_major_locator(MaxNLocator(n_ticks, prune=None))
    else: 
        ymin,ymax = ax.get_ylim()
        xmin,xmax = ax.get_xlim()
        print(ymin-lgap, ymax+ugap)
        ax.set_ylim(ymin-lgap if not ylower else ylower,ymax+ugap if not yupper else yupper)
        ax.set_xlim(xmin if not xlower else xlower, xmax if not xupper else xupper)
        if remove_top_tick:
            yticks = ax.yaxis.get_major_ticks()
            yticks[-1].label1.set_visible(False)
            yticks[-1].tick1line.set_visible(False)
    if xticks:
        ax.set_xticks(xticks)
    plt.savefig(f'{name}_LBLD.png',dpi=900,bbox_inches='tight')
    name = os.path.splitext(name)[0]
    ax.set_xticklabels([])
    ax.set_yticklabels([])
    ax.set_xlabel('')
    ax.set_ylabel('')
    ax.set_title('')

    frame1 = plt.gca()
    frame1.legend().set_visible(False)
    if tight_layout:
        plt.tight_layout()
    plt.savefig(f'{name}_UNLBLD.pdf', dpi=1400, bbox_inches='tight')
    plt.savefig(f'{name}_UNLBLD.png', dpi=900, bbox_inches='tight')
    plt.clf()