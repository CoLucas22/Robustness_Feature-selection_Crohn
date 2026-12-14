subsampling <- function(df, seed) {
    set.seed(seed)
  # Function to subsample 80% of the rows from a dataframe

  sampled_indices <- sample(seq_len(nrow(df)), size = floor(0.8 * nrow(df)), replace = FALSE)
  return(df[sampled_indices, ])
}