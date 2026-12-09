# import the necessary packages
import argparse

import anndata as ad
import decoupler as dc
import numpy as np
import pandas as pd


def working_anndata(adata, use_raw=False):
    """Copy of the expression data without empty observations.

    decoupler 2.x drops observations without any non-zero value and then
    returns a new object instead of writing into the input, and consensus
    combines every score_* entry already present in obsm. Running the methods
    on this minimal copy avoids both; the scores are copied back afterwards.

    >>> import numpy as np
    >>> adata = ad.AnnData(X=np.array([[0.0, 0.0], [1.0, 2.0]]))
    >>> work = working_anndata(adata)
    1 observations without counts get NaN scores
    >>> work.n_obs, len(work.obsm)
    (1, 0)
    """
    src = adata.raw if use_raw else adata
    nonzero = np.asarray((src.X != 0).sum(axis=1)).ravel() > 0
    if not nonzero.all():
        print(f"{int((~nonzero).sum())} observations without counts get NaN scores")
    return ad.AnnData(
        X=src.X[nonzero],
        obs=pd.DataFrame(index=adata.obs_names[nonzero]),
        var=pd.DataFrame(index=src.var_names),
    )


def copy_scores_back(work, adata):
    """Copy score_* / padj_* entries to adata, NaN for dropped observations."""
    for key in work.obsm:
        if key.startswith(("score_", "padj_")):
            adata.obsm[key] = (
                work.obsm[key].reindex(adata.obs_names).rename_axis(None)
            )


# define arguments for the script
parser = argparse.ArgumentParser()

# add AnnData input file option
parser.add_argument(
    "-i", "--input",
    help=(
        "AnnData or table input file. Table input is meant for a single "
        "comparison, not gene x cells"
    ),
    required=True
)
# add network input file option
parser.add_argument(
    "-n", "--input_network", help="Network input file", required=True
)

# output file prefix
parser.add_argument(
    "-o",
    "--output",
    help="output files prefix",
    default=None,
)

# path to save Activities AnnData file
parser.add_argument(
    "-a",
    "--activities_path",
    help="Path to save Activities AnnData file",
    default=None,
)

# Column for stat to use when providing a table
parser.add_argument(
    "--stat",
    help="Stat to use when providing a table. Default is 'log2FC'.",
    default="log2FC",
)
# Optional column for p-value or FDR in the table
parser.add_argument(
    "--p_value_column",
    required=False,
    help="Column name in the table with p-values or FDRs.",
    default=None,
)
# Optional column for FDR threshold when given a table
parser.add_argument(
    "--p_value_threshold",
    required=False,
    type=float,
    help="Column name in the table with FDRs.",
    default=0.05
)

# Column name in net with source nodes
parser.add_argument(
    "-s",
    "--source",
    help="Column name in net with source nodes.",
    default="source",
)

# Column name in net with target nodes
parser.add_argument(
    "-t",
    "--target",
    help="Column name in net with target nodes.",
    default="target",
)

# Column name in net with weights.
parser.add_argument(
    "-w", "--weight", help="Column name in net with weights.", default="weight"
)

# add boolean argument for use_raw
parser.add_argument(
    "--use_raw",
    action="store_true",
    default=False,
    help="Whether to use the raw part of the AnnData object",
)

# add argument for min_cells
parser.add_argument(
    "--min_n",
    help="Minimum of targets per source. If less, sources are removed.",
    default=5,
    type=int,
)

# add activity inference method option
parser.add_argument(
    "-m",
    "--method",
    help="Activity inference method",
    default="mlm",
    required=True,
)

# add activity inference method option
parser.add_argument(
    "-g",
    "--var_gene_symbols_field",
    help="Gene symbols field",
    default=None,
)
args = parser.parse_args()

# check that either -o or --output is specified
if args.output is None:
    raise ValueError("Please specify either -o or --output")

# detect based on input file extension if the input file is AnnData or matrix
if args.input.endswith(".h5ad"):
    input_type = "AnnData"
elif args.input.endswith(".tsv") or args.input.endswith(".csv"):
    input_type = "matrix"
else:
    raise ValueError(
        "Invalid input file. Please provide a valid AnnData or matrix file."
    )

# read in the input file network input file
network = pd.read_csv(args.input_network, sep="\t")

if (
    args.source not in network.columns
    or args.target not in network.columns
    or args.weight not in network.columns
):
    raise ValueError(
        "Source, target, and weight columns are not present in the network"
    )

# decoupler 2.x expects the network columns to be called source, target and
# weight.
network = network[[args.source, args.target, args.weight]].rename(
    columns={args.source: "source", args.target: "target", args.weight: "weight"}
)

if input_type == "AnnData":
    # read in the AnnData input file
    adata = ad.read_h5ad(args.input)

    if args.var_gene_symbols_field and args.var_gene_symbols_field in adata.var.columns:
        # Storing index in a column called 'index_bak'
        adata.var['index_bak'] = adata.var.index
        adata.var.set_index(args.var_gene_symbols_field, inplace=True)
        # 2.x refuses repeated feature names; keep the first gene of each
        # symbol under its name (the others get a "-1", "-2" suffix).
        n_dup = int(adata.var_names.duplicated().sum())
        if n_dup:
            print(f"{n_dup} repeated gene symbols made unique")
            adata.var_names = adata.var_names.astype(str)
            adata.var_names_make_unique()
else:
    # read in the matrix input file, genes in rows and columns for stats
    adata = pd.read_csv(args.input, sep="\t", index_col=0)
    if args.stat not in adata.columns:
        raise ValueError(f"Stat column {args.stat} not found in input table header.")
    if args.p_value_column and args.p_value_column not in adata.columns:
        raise ValueError(
            f"P-value column {args.p_value_column} not found in input table header."
        )
    if args.p_value_column and args.p_value_threshold is not None:
        adata = adata[adata[args.p_value_column] <= args.p_value_threshold]

    adata = adata[[args.stat]].T

# 1.x run_consensus combined ulm, mlm and the normalised weighted sum; in 2.x
# that is decouple() with waggr(fun="wsum") and cons=True.
method_kwargs = dict(tmin=args.min_n, verbose=True)
data = adata
if input_type == "AnnData":
    data = working_anndata(adata, use_raw=args.use_raw)

if args.method in ("mlm", "ulm"):
    res = getattr(dc.mt, args.method)(data=data, net=network, **method_kwargs)
elif args.method == "consensus":
    res = dc.mt.decouple(
        data=data,
        net=network,
        methods=["ulm", "mlm", "waggr"],
        args={"waggr": {"fun": "wsum"}},
        cons=True,
        **method_kwargs,
    )
    if isinstance(res, dict):
        res = res["score_consensus"], res["padj_consensus"]
else:
    raise ValueError(f"Unknown method {args.method}")

if input_type == "AnnData":
    copy_scores_back(data, adata)

# 2.x stores scores in obsm["score_<method>"] and p-values in
# obsm["padj_<method>"] (1.x: <method>_estimate / <method>_pvals). The p-values
# are FDR-adjusted for ulm and consensus, but stay unadjusted for mlm.
score_key = f"score_{args.method}"
padj_key = f"padj_{args.method}"
pval_col = f"{args.method}_pvals" if args.method == "mlm" else f"{args.method}_padj"

if args.output is not None:
    if input_type == "AnnData":
        combined_df = pd.concat(
            [adata.obsm[score_key], adata.obsm[padj_key]], axis=1
        )
    else:
        tf_est, tf_padj = res
        combined_df = pd.DataFrame(
            {
                # index is written, so no need for the set names
                f"{args.method}_estimate": tf_est.iloc[0],
                pval_col: tf_padj.iloc[0],
            }
        )
        # sort ascending on the p-values
        combined_df.sort_values(by=pval_col, inplace=True)

    # Save the combined dataframe to a file
    combined_df.to_csv(args.output + ".tsv", sep="	")

# if args.activities_path is specified, generate the activities AnnData
# and save the AnnData object to the specified path
if args.activities_path is not None and input_type == "AnnData":
    acts = dc.pp.get_obsm(adata, key=score_key)
    acts.write_h5ad(args.activities_path)
