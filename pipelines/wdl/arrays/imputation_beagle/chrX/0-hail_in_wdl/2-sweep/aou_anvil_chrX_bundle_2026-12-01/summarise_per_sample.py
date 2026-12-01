import sys, pandas as pd, numpy as np
def summarise(path):
    d = pd.read_csv(path, sep="\t")
    rows = []
    for stratum in ["PAR1", "nonPAR"]:
        for sex in ["XX", "XY", "all"]:
            g = d[(d.stratum == stratum) & ((d.sex == sex) | (sex == "all"))]
            r = dict(stratum=stratum, sex=sex, n=len(g))
            for t in ("SNP", "INDEL"):
                r[t + "_recall"] = g[t + "_TRUTH_TP"].sum() / (g[t + "_TRUTH_TP"].sum() + g[t + "_TRUTH_FN"].sum())
                r[t + "_prec"] = g[t + "_QUERY_TP"].sum() / (g[t + "_QUERY_TP"].sum() + g[t + "_QUERY_FP"].sum())
            r["SNP_recall_mean"] = g.SNP_RECALL.mean(); r["SNP_prec_mean"] = g.SNP_PREC.mean()
            sw, fl = g.PHASING_SWITCH_ERRORS.sum(), g.PHASING_FLIP_ERRORS.sum()
            inf = (g.sc_informative - g.PHASING_PHASE_BLOCKS).clip(lower=0).sum()
            het = (g.query_het_TP_sites - g.PHASING_PHASE_BLOCKS).clip(lower=0).sum()
            r.update(switch=sw, flip=fl, sc_inf=inf, het_tp=het,
                     sw_rate_sc=sw / inf if inf else np.nan, swfl_rate_sc=(sw + fl) / inf if inf else np.nan,
                     sw_rate_het=sw / het if het else np.nan,
                     blocks_mean=g.PHASING_PHASE_BLOCKS.mean(), block_median=g.phase_block_median_bp.median(), block_max=g.phase_block_max_bp.max())
            rows.append(r)
    return pd.DataFrame(rows)
if __name__ == "__main__":
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
    t = summarise(sys.argv[1]); print(t.round(4).to_string(index=False))
