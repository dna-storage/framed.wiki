Analyzing sequencing data is done in 2 phases. The first phase is a new tool, controlled similarly to the fault injection tool, that takes in the sequencing data and runs it through the decode portion of the pipeline. Because sequencing data is unknown, e.g. each strand's identity isn't known until decoding, data cannot be collected initially for sequencing like we collected for fault injection. Since we would like to have this kind of in-depth analysis available to sequencing data, the first pass simply needs to generate a mapping between each sequencing read and its index that identifies which encoded strand it has originated from. The second phase utilizes the exact same fault injection setup and code to further analyze the sequencing data so that probes can be used to generate in-depth error analysis. The next sections demonstrate how to configure this first phase of analysis and how to utilize the results in a fault injection run.

# Indexing Sequenced DNA

## Sequencing Config Files


# Fault Injection Analysis of Indexed DNA

