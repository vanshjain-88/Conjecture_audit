Yesterday Anthropic published Claude Conjectures, a catalog of about 300 AI-generated candidate discoveries in biology that haven't been confirmed yet. I picked one and tried to verify it independently.

Conjecture #229: spadefoot toads and mustache toads have lost BRCA1, a DNA-repair gene that mice can't survive without.

Using different methods from theirs (NCBI's own genome annotation, BLAST searches of two whole genomes, and six public transcriptomes, with control genes and shuffled-sequence negatives), I got the same answer. BRCA1 is gone.

I also found something the page doesn't mention. BRCA1 didn't disappear alone. Its neighbour NBR1, a gene that's active in almost every tissue, is missing from both genomes and from the RNA of all six frog lineages. In the genome, the genes on either side are joined with no assembly gap. That looks like a deletion of a whole block of genes, which changes the story: the BRCA1 loss could be a side effect of losing the block.

These are computational checks only, not experimental validation, and some open questions are listed in the write-up. I've sent this to the team through the conjecture's feedback form.

Write-up and fully reproducible code: https://doi.org/10.5281/zenodo.25376308

Catalogs like this one are an open invitation to check AI-generated science. A few hours of independent testing went beyond confirming the claim and showed it was bigger than stated.

#ComputationalBiology #Genomics #AIforScience
