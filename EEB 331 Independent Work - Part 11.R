#EEB331 Independent Work - Part 11
#Created by: Brianna Melanie Suliguin

#installing packages 
install.packages("igraph")
install.packages("stringr")

#setting library
library(dplyr)
library(ggplot2)
library(igraph)
library(stringr)
library(MASS)

#setting working directory
setwd("/Users/briannamelaniesuliguin/Desktop/EEB331") # set to your own local directory!

#adjusting plot margins
par(mar = c(4, 4, 4, 4))
par(xpd = TRUE)

#import data frame: marmot social interactions
data = read.csv("marmot_social_interactions_data.csv")
data = data |> 
  select(-fur_mark_1, -fur_mark_2)

#social interaction data frame
data_soc = data |> 
  select(-years_overlap, -avg_int_per_year)

#descriptive: adding meta data
metadata = read.csv("radseq_pedigree_metadata.csv")

##color coding by sex

#adding sexes to each uid
data_soc$sex_1 = metadata$sex[match(data_soc$uid_1, metadata$uid)]
data_soc$sex_2 = metadata$sex[match(data_soc$uid_2, metadata$uid)]

#making color vector for sex
sex_lookup <- data.frame(
  id  = c(data_soc$uid_1, data_soc$uid_2),
  sex = c(data_soc$sex_1, data_soc$sex_2)
  )

#remove duplicates
sex_lookup = sex_lookup[!duplicated(sex_lookup$id), ]

#creating data for graph
data_sex <- graph_from_data_frame(
  data_soc[, c("uid_1", "uid_2", "n_interactions")],
  directed = FALSE
  )

#sex as a vertex attribute
V(data_sex)$sex <- sex_lookup$sex[
  match(V(data_sex)$name, sex_lookup$id)
]
#making the color vector
sex <- ifelse(is.na(V(data_sex)$sex), "gray",
               ifelse(V(data_sex)$sex == "F", "pink", "lightgreen"))

#plotting social network
plot(
  data_sex,
  main = "Marmot Social Network Sorted by Sex",
  edge.width = E(data_sex)$n_interactions / 1.5, #scaling is really big so downsizing
  vertex.size = 10,
  vertex.label = NA,
  vertex.color = sex,
  layout = layout_with_fr(data_sex, weights = NA)
)

# add a legend for sex
legend(
  "left",
  legend = c("Female", "Male"),
  col = c("pink", "lightgreen"),
  pch = 19,
  pt.cex = 1,
  cex = 0.8,
  bty = "n",
  title = "Sex",
  title.cex = 0.9
)

##color coding by colony
#adding colonies to each uid
data_soc$col_1 = metadata$col_area[match(data_soc$uid_1, metadata$uid)]
data_soc$col_2 = metadata$col_area[match(data_soc$uid_2, metadata$uid)]

#making color vector for col
col_lookup <- data.frame(
  id  = c(data_soc$uid_1, data_soc$uid_2),
  col = c(data_soc$col_1, data_soc$col_2)
)

#remove duplicates
col_lookup = col_lookup[!duplicated(col_lookup$id), ]

#creating data for graph
data_col <- graph_from_data_frame(
  data_soc[, c("uid_1", "uid_2", "n_interactions")],
  directed = FALSE
)

#col as a vertex attribute
V(data_col)$col <- col_lookup$col[
  match(V(data_col)$name, col_lookup$id)
]

# assign a unique color to each colony: roughly sorted by latitude and clustering
col_order = c(
  "rvannex",
  "river",
  "horsemound",
  "river_rivermound",
  "river_sagemound",
  "bench",
  "avalanche",
  "gothictown",
  "mm_aspen",
  "mm_maintalus",
  "boulder",
  "picnic_lower",
  "picnic_middle",
  "picnic_upper",
  "northpk"
)

col_palette = grDevices::hcl.colors(length(col_order), "Spectral")
col_map = setNames(col_palette, col_order)

V(data_col)$color = col_map[V(data_col)$col]

#plotting social network
plot(
  data_col,
  main = "Marmot Social Network Sorted by Colony",
  edge.width = E(data_col)$n_interactions / 1.5, #scaling is really big so downsizing
  vertex.size = 10,
  vertex.label = NA,
  vertex.color = V(data_col)$color,
  layout = layout_with_fr(data_col, weights = NA)
)

# editing colony names
col_order_legend = c(
  "River Annex",
  "River",
  "Horsemound",
  "Rivermound",
  "Sagemound",
  "Bench",
  "Avalanche",
  "Gothic Town",
  "Marmot Meadow Aspen",
  "Marmot Meadow Maintalus",
  "Boulder",
  "Picnic Lower",
  "Picnic Middle",
  "Picnic Upper",
  "North Picnic"
)

# add a legend
legend(
  "left",
  inset = c(-0.1, 0), 
  pch = 19,
  pt.cex = 0.5,
  cex = 0.8,
  bty = "n",
  title = "Colony",
  title.cex = 0.9,
  legend = col_order_legend,                
  col = col_palette
)

##color coding by relatedness
#important: relatedness is not a vertex attribute, it is a node attribute
load("rel.RData")

#extract relatedness object
rel = rel$relatedness

#choose which relatedness method: wang
rel = dplyr::select(rel, ind1.id, ind2.id, wang)

#remove entries without IDs for both marmots
#in ind1.id
data_rel = rel[
  !grepl("RMBL_marmot_no_label|RMBL_marmot_05-06_so", rel$ind1.id) &
    !grepl("cUID_unk_4167_marmot", rel$ind1.id) &
    !grepl("RMBL_marmot_no_label", rel$ind1.id),
]

#in ind2.id
data_rel = data_rel[
  !grepl("UID_4384_noear_sorte", data_rel$ind2.id),
]

#make a new column with the ID names in same format as data_soc columns
data_rel = data_rel |> 
  mutate(
    ind1_clean = sub(".*_(\\d+_\\d+)_.*", "\\1", ind1.id),
    ind2_clean = sub(".*_(\\d+_\\d+)_.*", "\\1", ind2.id)
  )

#check there are no more irregularities
data_rel[nchar(data_rel$ind2_clean) > 11, ] #0 rows: should be all clean

#make sure ind1 and ind2 in standard order: the lower ID number will always
#be classified as Individual 1
data_rel = data_rel |> 
  mutate(
    id_min = pmin(ind1_clean, ind2_clean),
    id_max = pmax(ind1_clean, ind2_clean)
  )

#on observation, there are some pairwise interactions whose relatedness
#were not calculated. make a version where omitted?

#how related is the data? what is the spread
ggplot(data_rel, aes(x = wang)) +
  geom_histogram(binwidth = 0.05, fill = "skyblue", color = "black") +
  labs(title = "Wang Relatedness of Marmots",
       x = "Wang Relatedness",
       y = "Count") +
  theme_minimal()

#plot by relatedness
rel_graph = graph_from_data_frame(
  d = data_rel,      
  directed = FALSE,  
  vertices = NULL
)

#sort relatedness by color
E(rel_graph)$color = ifelse(E(rel_graph)$wang < 0, "red",
                            ifelse(E(rel_graph)$wang < 0.1, "orange",
                                   ifelse(E(rel_graph)$wang < 0.2, "yellow",
                                          "green")))

E(rel_graph)$width = 0.3 + abs(E(rel_graph)$wang) * 2

plot(
  rel_graph,
  main = "Relatedness of Marmots Via Wang Estimator",
  vertex.size = 10,
  vertex.label = NA,
  edge.color = E(rel_graph)$color,
  edge.width = E(rel_graph)$width,
  layout = layout_with_fr(rel_graph)
)

legend(
  "left",
  legend = c(
    "<0",
    "0–0.1",
    "0.1–0.2",
    ">0.2"
  ),
  col = c("red", "orange", "yellow", "green"),
  pch = 19,
  pt.cex = 0.3,
  bty = "n",
  title = "Relatedness"
)

#this plot is really dense! let's visualize how many interactions of what kinds are present.

# compute proportions
edge_counts = as.data.frame(table(E(rel_graph)$color))

colnames(edge_counts) = c("color", "count")

edge_counts$color = factor(edge_counts$color,
                            levels = c("red", "orange", "yellow", "green"))

edge_counts$prop = edge_counts$count / sum(edge_counts$count)

ggplot(edge_counts, aes(x = "", y = prop, fill = color)) +
  geom_bar(stat = "identity", width = 1, color = "white") +
  coord_polar("y") +
  scale_fill_manual(
    values = c(
      "red" = "red",
      "orange" = "orange",
      "yellow" = "yellow",
      "green" = "green"
    ),
    labels = c(
      "red" = "<0",
      "orange" = "0–0.1",
      "yellow" = "0.1–0.2",
      "green" = ">0.2"
    )
  ) +
  labs(
    title = "Proportion of Edges by Wang Relatedness",
    fill = "Relatedness"
  ) +
  theme_void() +
  theme(legend.position = "right")

#let's highlight certain relationships: wang above 0.2 and wang below 0

#making graph
rel_graph <- graph_from_data_frame(
  d = data_rel,      
  directed = FALSE
)

# 2. Filter edges: keep only red or green edges
edges_to_keep <- E(rel_graph)[E(rel_graph)$wang < 0 | E(rel_graph)$wang >= 0.2]

# 3. Create a new graph with all nodes but only filtered edges
rel_graph_filtered <- make_empty_graph(n = vcount(rel_graph), directed = FALSE)
V(rel_graph_filtered)$name <- V(rel_graph)$name  # preserve node names

if (length(edges_to_keep) > 0) {
  edge_list <- t(ends(rel_graph, edges_to_keep))
  edge_vector <- as.vector(t(edge_list))
  rel_graph_filtered <- add_edges(rel_graph_filtered, edge_vector)
  
  # Set edge colors: red for negative, green for positive
  wang_vals <- E(rel_graph)[edges_to_keep]$wang
  E(rel_graph_filtered)$color <- ifelse(wang_vals < 0, "red", "green")
  E(rel_graph_filtered)$width <- 0.5
}

# 4. Plot
layout_coords <- layout_with_fr(rel_graph_filtered, niter = 500)

plot(
  rel_graph_filtered,
  vertex.size = 10,
  vertex.label = NA,
  edge.color = if(ecount(rel_graph_filtered) > 0) E(rel_graph_filtered)$color else NA,
  edge.width = if(ecount(rel_graph_filtered) > 0) E(rel_graph_filtered)$width else NA,
  layout = layout_coords
)

##Stats!
#make uid_1 and uid_2 in numerical order
data_soc = data_soc |> 
  mutate(
    id_min = pmin(uid_1, uid_2),
    id_max = pmax(uid_1, uid_2)
  )

#add relatedness to data_soc
data_soc = data_soc |>
  left_join(
    data_rel |>
      select(id_min, id_max, wang),
    by = c("id_min", "id_max")
  )

#add relatedness to data_sex
data_rel = data_rel |>
  left_join(
    data_rel |>
      select(id_min, id_max, wang),
    by = c("id_min", "id_max")
  )

##creating a model for relatedness and n interactions

#test 1: linear model
rel_mod1 = lm(n_interactions ~ wang, data = data_soc)
summary(rel_mod1)

#hypothesis: wang genetic relatedness increases, number of interactions increase significantly
#p ≈ 1.9e-09: significant
#R² = 0.0348, linear model really tight fit
#conundrum hm
#try count: account for the skewed data set and will only consider 0 or greater interaction number

#test 2: count model, better for skewed distributions
rel_mod2 = glm.nb(n_interactions ~ wang, data = data_soc)
summary(rel_mod2)

#p ≈ 2.05e-09: yay still significant
#theta = 0.08, variance >> mean
#better fit of data
#relatedness increases interactions multiplicatively

##correlations of sex and interactions
#set binary variable
data_soc = data_soc |>
  mutate(
    same_sex = ifelse(sex_1 == sex_2, 1, 0)
  )

corr_mod1 = glm.nb(n_interactions ~ same_sex, data = data_soc)
summary(corr_mod1)

#p-value = 0.0823: not significant

#correlations of colony and interactions
data_soc = data_soc |>
  mutate(
    same_col = ifelse(col_1 == col_2, 1, 0)
  )

corr_mod2 = glm.nb(n_interactions ~ same_col, data = data_soc)
summary(corr_mod2)

#p-value = 0.0508, multiplicative effects: very close to significant threshold
