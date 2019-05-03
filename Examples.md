This page contains R vignettes showing use cases for netDx.

1. **[Run 10-fold cross-validation for binary classification:](https://github.com/BaderLab/netDx-manual/blob/master/docs/_static/images/netdx_wiki/BreastCancer.pdf)** This vignette shows the building blocks for feature selection and sample classification. Two types of input data are used, gene expression and copy number variants, the latter being an extremely sparse form of genomic data.
1. **[Perform 4-way classification of a tumour with gene-level networks:](https://github.com/BaderLab/netDx-manual/blob/master/docs/_static/images/netdx_wiki/Medulloblastoma.pdf)** This vignette shows an example of classifying a medulloblastoma tumour as one of four known subtypes based on its gene signature profile.
1. **[Run nested cross-validation for binary classification:](https://github.com/BaderLab/netDx/wiki/Tutorial:-Nested-Cross-Validation-with-Multiple-Datatypes)** This R notebook shows you how to run nested cross-validation with multiple datatypes and similarity metrics, with one simple function call.
1. **[Plot predictor results:](https://github.com/BaderLab/netDx/wiki/Tutorial:-Plot-results-of-netDx-predictor)** This R notebook shows you how to visualize the results of a predictor run, including Cytoscape-driven network visualizations of selected features, of patient similarity.
* Notebook doing the same thing in [one function call](https://github.com/BaderLab/netDx/wiki/Tutorial:-Plot-netDx-results-in-one-function-call).

R scripts to run the vignettes are available under `examples/` in the netDx repository. 