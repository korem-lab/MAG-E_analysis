import glob
from os.path import join
import sys
import ms_utils 

if __name__ == '__main__':
    # Directory with all the real (prefix: real), CAMISIM (prefix: cami) and MAG-E (prefix: maggie) derived mOTUs files
    mash_dir = sys.argv[1]

    # compute MASH real vs simulated distances
    real_msh = sorted(glob.glob(join(mash_dir, 'real_*.msh')))
    cami_msh = sorted(glob.glob(join(mash_dir, 'cami_*.msh')))
    maggie_msh = sorted(glob.glob(join(mash_dir, 'maggie_*.msh')))
    mash_dist_real_v_cami = ms_utils.compute_MASH_distance(real_msh, cami_msh,'real','cami', mash_dir, 'real_v_cami')
    mash_dist_real_v_maggie = ms_utils.compute_MASH_distance(real_msh, maggie_msh,'real','maggie', mash_dir, 'real_v_maggie')

    # compute MASH against self for structure analysis
    mash_dist_real_v_real = ms_utils.compute_MASH_distance(real_msh, real_msh, 'real', 'real', mash_dir,'real_v_real')
    mash_dist_cami_v_cami = ms_utils.compute_MASH_distance(cami_msh, cami_msh, 'cami', 'cami', mash_dir,'cami_v_cami')
    mash_dist_maggie_v_maggie = ms_utils.compute_MASH_distance(maggie_msh, maggie_msh, 'maggie', 'maggie', mash_dir,'maggie_v_maggie')

    # write dataframes
    mash_dist_real_v_cami.to_csv(join('real_v_cami_mash_dist.csv'))
    mash_dist_real_v_maggie.to_csv(join('real_v_maggie_mash_dist.csv'))
    mash_dist_real_v_real.to_csv(join('real_v_real_mash_dist.csv'))
    mash_dist_cami_v_cami.to_csv(join('cami_v_cami_mash_dist.csv'))
    mash_dist_maggie_v_maggie.to_csv(join('maggie_v_maggie_mash_dist.csv'))
