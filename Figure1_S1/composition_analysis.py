import glob
import sys
import ms_utils 
from os.path import join

if __name__ == '__main__':

    # Directory with all the real (prefix: real), CAMISIM (prefix: cami) and MAG-E (prefix: maggie) derived mOTUs files
    motus_dir = sys.argv[1]

    # compute alpha diversity motus
    a_diversity = ms_utils.alpha_diversity_MOTUS(sorted(glob.glob(join(motus_dir, '*.mts'))))
    # compute beta diversity real vs sim
    real_mts = sorted(glob.glob(join(motus_dir, 'real*.mts')))
    cami_mts = sorted(glob.glob(join(motus_dir, 'cami*.mts')))
    maggie_mts = sorted(glob.glob(join(motus_dir, 'maggie*.mts')))
    bc_dist_real_v_cami = ms_utils.bray_curtis_dist_MOTUS(real_mts, cami_mts)
    bc_dist_real_v_maggie = ms_utils.bray_curtis_dist_MOTUS(real_mts, maggie_mts)
    # compute beta diversity against self for structure analysis
    bc_dist_real_v_real = ms_utils.bray_curtis_dist_MOTUS(real_mts, real_mts)
    bc_dist_cami_v_cami = ms_utils.bray_curtis_dist_MOTUS(cami_mts, cami_mts)
    bc_dist_maggie_v_maggie = ms_utils.bray_curtis_dist_MOTUS(maggie_mts, maggie_mts)

    # write dataframes
    a_diversity.to_csv(join('alpha_diversities.csv'))
    bc_dist_real_v_cami.to_csv(join('real_v_cami_bcmotus.csv'))
    bc_dist_real_v_maggie.to_csv(join('real_v_maggie_bcmotus.csv'))
    bc_dist_real_v_real.to_csv(join('real_v_real_bcmotus.csv'))
    bc_dist_cami_v_cami.to_csv(join('cami_v_cami_bcmotus.csv'))
    bc_dist_maggie_v_maggie.to_csv(join('maggie_v_maggie_bcmotus.csv'))