# Introduction
In this example, we will use netDx to run **nested cross-validation design** using multiple datatypes and custom similarity metrics.

In the nested design, cross-validation is performed repeatedly over multiple random splits of the data into train and blind test partitions. Feature selected networks are those that consistently score highly across the multiple splits.

Conceptually, this is what the higher-level logic looks like for a nested cross-validation design with 10-fold CV in the inner loop, and 100 splits in the outer loop:

_(Note: these aren’t real function calls; this block just serves to illustrate the concept of the nested CV design for our purposes)_
```
outerLoop <- 100     # num times to split data into train/blind test samples
innerLoop <- 10      # num folds for cross-validation, also max score for a network
netScores <- list()  # collect <outerLoop> set of netScores
perf <- list()       # collect <outerLoop> set of test evaluations

for k in 1:outerLoop
 [train, test] <- splitData(80:20) # split data using RNG seed
 netScores[[k]] <- runCV(train)
 perf[[k]] <- collectPerformance(netScores[[k]], test)
end
```

# Setup
```
suppressWarnings(suppressMessages(require(netDx)))
suppressWarnings(suppressMessages(require(netDx.examples)))
```
# Data
In this example, we use data from The Cancer Genome Atlas ([http://cancergenome.nih.gov/](http://cancergenome.nih.gov/)), downloaded from the PanCancer Survival project ([https://www.synapse.org/#!Synapse:syn1710282](https://www.synapse.org/#!Synapse:syn1710282)). We integrate gene expression profiles and clinical variables from renal clear cell carcinoma tumours to predict poor and good survival (Refs 1-2). The data are from 150 tumours and the classes are `SURVIVEYES` and `SURVIVENO`.
```
load(sprintf("%s/extdata/nestedCV_input.rda",
             path.package("netDx.examples")))
head(pheno)
##             ID age grade     stage STATUS_INT     STATUS
## 1 TCGA-AK-3428  62    G2 Stage III          1 SURVIVEYES
## 2 TCGA-AK-3434  72    G2   Stage I          1 SURVIVEYES
## 3 TCGA-B0-4688  46    G4  Stage IV          0  SURVIVENO
## 4 TCGA-B0-4690  65    G3  Stage IV          0  SURVIVENO
## 5 TCGA-B0-4691  55    G3  Stage IV          0  SURVIVENO
## 6 TCGA-B0-4693  72    G4 Stage III          0  SURVIVENO
```

# Design custom patient similarity networks (features)
netDx allows the user to define a custom function that takes patient data and variable groupings as input, and returns a set of patient similarity networks (PSN) as output. The user can customize what datatypes are used, how they are grouped, and what defines patient similarity for a given datatype. When running the predictor (next section), the user simply passes this custom function as an input variable (the `makeNetFunc` parameter).

_**Note:**_ While netDx provides a high degree of flexibility in achieving your design of choice, it is up to the user to ensure that the design, i.e. the similarity metric and variable groupings, is appropriate for your application. Domain knowledge is almost likely required for good design.

netDx requires that this function take some generic parameters as input. These include:

* `dataList`: the patient data
* `groupList`: sets of input data that would correspond to individual networks (e.g. genes grouped into pathways)
* `netDir`: the directory where the resulting PSN would be stored.
This section provides more details on the `dataList` and `groupList` variables.

``dataList``
This contains the input patient data for the predictor. Each key is a datatype, while each value is the corresponding data matrix. Note that columns are patients and rows are unit names (e.g. genes for rna, or variable names for clinical data).

**Important:** The software expects the patient order in the columns to match the row order in the `pheno` table.

The names are datatypes:
```
names(dats)
```
```
## [1] "clinical" "rna"
```
The `rna` container has the patient gene expression matrix:
```
head(dats[["rna"]][,1:6])
```
```
##         TCGA-AK-3428 TCGA-AK-3434 TCGA-B0-4688 TCGA-B0-4690 TCGA-B0-4691
## ZNF121       72.1289      47.3807      64.2683      81.1642         22.5
## OR2J3         0.0000       0.0000       0.0000       0.0000          0.5
## HMOX1     10726.8908    3753.7897     675.0007    6300.2797       7766.0
## SYT4          0.0000       0.0000       0.0000       0.0000          2.5
## GPR137C      39.9160      38.3558     409.1136      30.5297         17.5
## AKAP12     5680.6723    2663.4704    1041.5136    3684.7812       3173.5
##         TCGA-B0-4693
## ZNF121       84.6178
## OR2J3         0.0000
## HMOX1      7550.1990
## SYT4          0.0000
## GPR137C      27.4436
## AKAP12     4267.9413
```

The `clinical` entry has the clinical data matrix:
```
head(dats[["clinical"]][,1:6])
```
```
##       TCGA-AK-3428 TCGA-AK-3434 TCGA-B0-4688 TCGA-B0-4690 TCGA-B0-4691
## age             62           72           46           65           55
## grade            1            1            3            2            2
## stage            3            1            4            4            4
##       TCGA-B0-4693
## age             72
## grade            3
## stage            3
```
Look at the number of units per datatype:
```
lapply(dats, nrow)
```
```
## $clinical
## [1] 3
## 
## $rna
## [1] 20530
```

## groupList
This object tells the predictor how to group units when constructing a network. For examples, genes may be grouped into a network representing a pathway. This object is a list; the names match those of `dataList` while each value is itself a list and reflects a potential network.
```
names(groupList)
```
```
## [1] "rna"      "clinical"
```
For example, here are the networks to be created with RNA data. Genes corresponding to pathways are to be grouped into individual network. Such a groupList would create pathway-level networks:
```
groupList[["rna"]][1:3]
```
```
## $GUANOSINE_NUCLEOTIDES__I_DE_NOVO__I__BIOSYNTHESIS
##  [1] "NME7"   "NME6"   "RRM2B"  "GMPS"   "NME2"   "NME3"   "NME4"  
##  [8] "NME5"   "RRM2"   "NME1"   "GUK1"   "RRM1"   "IMPDH2" "IMPDH1"
## 
## $RETINOL_BIOSYNTHESIS
##  [1] "RDH10" "DHRS4" "LRAT"  "LIPC"  "CES5A" "DHRS9" "RDH11" "DHRS3"
##  [9] "CES1"  "RBP1"  "CES4A" "RBP2"  "PNLIP" "RBP5"  "RBP4"  "CES2" 
## 
## $`MUCIN_CORE_1_AND_CORE_2__I_O__I_-GLYCOSYLATION`
##  [1] "GALNT1"  "GCNT4"   "GALNT7"  "GCNT3"   "GCNT7"   "GALNT6"  "GALNT4" 
##  [8] "GALNT5"  "ST3GAL2" "ST3GAL1" "ST3GAL4" "GALNT10" "GALNT15" "GALNTL6"
## [15] "B3GNT3"  "GALNT16" "GALNT18" "GALNT11" "GALNT12" "GCNT1"   "C1GALT1"
## [22] "GALNT13" "GALNT14" "WBSCR17" "GALNT8"  "GALNT9"  "GALNT2"  "GALNT3"
```
For clinical data, we want to keep each variable as its own network:
```
head(groupList[["clinical"]])
```
```
## $age
## [1] "age"
## 
## $grade
## [1] "grade"
## 
## $stage
## [1] "stage"
```

To speed up this example, reduce the number of input networks created by limiting to three pathways (_prediction may not be great!)_:
```
groupList[["rna"]] <- groupList[["rna"]][1:3]
```

## Define patient similarity for each network
This function is defined by the user and tells the predictor how to create networks from the provided input data.

**This function must take `dataList`,`groupList`, and `netDir` as input variables.** The residual `...` parameter serves to pass additional variables to `makePSN_NamedMatrix()`, notably `numCores`.

In this particular example, the custom similarity function does the following:

Creates _pathway-level networks from RNA _data using the default Pearson correlation measure ```makePSN_NamedMatrix(writeProfiles=TRUE,...)```
Creates _variable-level networks from clinical _data using a custom similarity function of normalized difference: ```makePSN_NamedMatrix(writeProfiles=FALSE,simMetric="custom",customFunc=normDiff)```.

```
KIRC_makeNets <- function(dataList, groupList, netDir,...) {
    netList <- c()
    # make RNA nets: group by pathway
    if (!is.null(groupList[["rna"]])) { 
    netList <- makePSN_NamedMatrix(dataList$rna, 
                    rownames(dataList$rna),
                groupList[["rna"]],netDir,verbose=FALSE, 
                writeProfiles=TRUE,...) 
    netList <- unlist(netList)
    cat(sprintf("Made %i RNA pathway nets\n", length(netList)))
    }
    
    # make clinical nets,one net for each variable
    netList2 <- c()
    if (!is.null(groupList[["clinical"]])) {
    netList2 <- makePSN_NamedMatrix(dataList$clinical, 
        rownames(dataList$clinical),
        groupList[["clinical"]],netDir,
        simMetric="custom",customFunc=netDx::normDiff, # custom function
        sparsify=TRUE,verbose=TRUE,append=TRUE,...)
    }
    netList2 <- unlist(netList2)
    cat(sprintf("Made %i clinical nets\n", length(netList2)))
    netList <- c(netList,netList2) 
    cat(sprintf("Total of %i nets\n", length(netList)))
    return(netList)
}
```
**Note:** `dataList` and `groupList` are generic containers that can contain whatever object the user requires to create PSN. **The custom function gives the user complete flexibility in feature design.** For instance, a dataset with mutation data may pass `GenomicRanges objects in `dataList`, to represent patient mutations, and `groupList` would contain `GenomicRanges` corresponding to loci to be grouped together in the resulting network.


# Run nested cross-validation

# Examine results directory

# sessionInfo

# References
