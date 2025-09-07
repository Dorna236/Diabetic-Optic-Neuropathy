# ================================
# Drug Repositioning via Enrichr / LINCS (R)
# Expanded apoptosis signature
# ================================

# ---- 0) Packages ----
req <- c("enrichR","dplyr","stringr","tidyr","purrr","ggplot2","readr","pheatmap")
new <- req[!vapply(req, requireNamespace, logical(1), quietly = TRUE)]
if(length(new)) install.packages(new)
lapply(req, library, character.only = TRUE)

# ---- 1) Expanded gene signature ----
up_genes   <- c("BAX","CASP3","TP53","BAK1","BAD","APAF1","BID")
down_genes <- c("BCL2","MCL1","BCL2L1","XIAP")

stopifnot(length(up_genes)>0, length(down_genes)>0)

# ---- 2) Enrichr Libraries ----
libs_up   <- c("LINCS_L1000_Chem_Pert_up", "Drug_Perturbations_from_GEO_up")
libs_down <- c("LINCS_L1000_Chem_Pert_down", "Drug_Perturbations_from_GEO_down")

avail <- tryCatch(listEnrichrDbs(), error=function(e) NULL)
if(!is.null(avail)){
  libs_up   <- libs_up[libs_up %in% avail$libraryName]
  libs_down <- libs_down[libs_down %in% avail$libraryName]
}
if(!length(libs_up) || !length(libs_down)) stop("Required Enrichr libraries not found.")

# ---- 3) Query Enrichr ----
message("Querying Enrichr ...")
res_up   <- enrichr(genes=up_genes, databases=libs_up)
res_down <- enrichr(genes=down_genes, databases=libs_down)

# ---- 4) Clean results ----
clean_terms <- function(df){
  df %>% transmute(
    Term = Term,
    CompoundRaw = Term,
    Compound = CompoundRaw %>% 
      str_replace("[\\|].*$","") %>% 
      str_replace("\\s*-.*$","") %>% 
      str_replace("_.*$","") %>% 
      str_trim() %>% 
      tolower(),
    P.value = P.value,
    Adj.P = Adjusted.P.value,
    CombinedScore = Combined.Score,
    OddsRatio = Odds.Ratio
  ) %>% filter(!is.na(Compound))
}

res_up_tidy   <- bind_rows(lapply(res_up, clean_terms), .id="Library") %>% mutate(direction="up")
res_down_tidy <- bind_rows(lapply(res_down, clean_terms), .id="Library") %>% mutate(direction="down")

# ---- 5) Flag Quercetin ----
res_all <- bind_rows(res_up_tidy, res_down_tidy) %>%
  mutate(is_quercetin = grepl("quercetin", Compound, ignore.case=TRUE))

# ---- 6) Combine evidence per compound ----
combine_side <- function(df){
  df %>% mutate(score_side=-log10(pmax(Adj.P,1e-300))) %>%
    group_by(Compound) %>%
    summarize(score=max(score_side, na.rm=TRUE),
              best_term=CompoundRaw[which.max(score_side)],
              .groups='drop')
}

up_score   <- combine_side(res_up_tidy)   %>% rename(score_up=score, best_up_term=best_term)
down_score <- combine_side(res_down_tidy) %>% rename(score_down=score, best_down_term=best_term)

combo <- full_join(up_score, down_score, by="Compound") %>%
  mutate(score_up = replace_na(score_up,0),
         score_down = replace_na(score_down,0),
         total_score = score_up + score_down,
         is_quercetin = grepl("quercetin", Compound, ignore.case=TRUE)) %>%
  arrange(desc(total_score))

# ---- 7) Export ----
readr::write_csv(combo, "drug_repositioning_apoptosis_enrichr.csv")
message("Saved: drug_repositioning_apoptosis_enrichr.csv")

# ---- 8) Quick look: top hits and Quercetin ----
head_rows <- combo %>% slice_head(n=25)
q_rows <- combo %>% filter(is_quercetin)
print(head_rows)
if(nrow(q_rows)){
  message("\n*** Quercetin detected ***\n")
  print(q_rows)
}else{
  message("\nNOTE: Quercetin not among top hits. Consider more genes or cell line-specific analysis.")
}

# ---- 9) Optional: Bar plot ----
plot_df <- head_rows %>% mutate(Compound=str_to_title(Compound))
if(nrow(plot_df) > 0){
  ggplot(plot_df, aes(x=reorder(Compound,total_score), y=total_score, fill=is_quercetin)) +
    geom_col() +
    coord_flip() +
    labs(x=NULL, y="-log10(FDR) up+down", title="Top compounds vs. expanded apoptosis signature") +
    theme_bw() +
    theme(legend.position="none")
}

# ---- 10) Optional: Heatmap of top 20 compounds on up/down genes ----
top_genes <- c(up_genes, down_genes)
top_compounds <- head_rows$Compound[1:20]
gene_matrix <- matrix(NA, nrow=length(top_compounds), ncol=length(top_genes),
                      dimnames=list(top_compounds, top_genes))

for(comp in top_compounds){
  for(g in top_genes){
    # For simplicity: score = -log10(adj.p) if present
    score_up <- res_up_tidy %>% filter(Compound==comp & Term==g) %>% pull(Adj.P)
    score_down <- res_down_tidy %>% filter(Compound==comp & Term==g) %>% pull(Adj.P)
    val <- ifelse(length(score_up)>0, -log10(score_up),
                  ifelse(length(score_down)>0, -log10(score_down), NA))
    gene_matrix[comp,g] <- val
  }
}
pheatmap::pheatmap(gene_matrix, cluster_rows=TRUE, cluster_cols=TRUE, main="Compound vs Gene heatmap")

# 
res_all %>% filter(grepl("quercetin", Compound, ignore.case = TRUE))
combo %>% filter(tolower(Compound) %in% c("quercetin", "quercetin hydrate"))
if(nrow(res_all %>% filter(grepl("quercetin", Compound, ignore.case = TRUE))) > 0){
  message("Quercetin detected in results!")
} else {
  message("Quercetin not present in results.")
}