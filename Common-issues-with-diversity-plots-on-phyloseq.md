Here a list of snippets used to solve common issues with diversity plots while using the _phyloseq_ package.


***
# Required libraries

Required libraries for the basic phyloseq analysis include the following:

```
library(phyloseq) # also the basis of data object. Data analysis and visualization for diversity data
library(RColorBrewer) # nice color options
library(viridis) #Viridis color library, the default in the GLab
library(ggpubr) # used for stripping and manipulating legends
library(ggplot2) # The main plotting package
library(patchwork) #To construct composite plots
```

Additional libraries might be leaded for specific solutions, and will be presented at the start of each recipe. All the plot use the `glab_theme` custom theme for our lab. You can get the code [here](xxxx) or change the base theme. 

***
# Bar plots
## Basic code for a ready to publish bar plots

>N.B. In this example my plot size is `width=12 heigh=8`, and so the `base_size` of the theme needs to be increased to 20. Change it accordingly to your plot size.

```
plot_bar(prok_ra_phyla, fill="Phylum", x="station") + 

scale_y_continuous(labels=c(0,25,50,75,100)) +

labs(x="",
     y="Relative Abundance (%)",
     fill="Phyla") +

theme_glab(base_size = 20) + 
theme(legend.position = "right")
```

<img src="https://user-images.githubusercontent.com/4457601/206921093-75caab6d-8047-4565-91ae-f8d3aed7cec7.png" alt="drawing" width="70%"/>


***
## Getting the stacked barplot to 100%

To get the staked barplot to show the full 100% be sure to use `NArm=FALSE` when doing your `tax_glom`

```
## Agglomerate at a specific taxonomic level at the Genus level
prok_ra_genus = tax_glom(prok_ra, "Genus", NArm = FALSE)
prok_ra_family = tax_glom(prok_ra, "Family", NArm = FALSE)
prok_ra_order = tax_glom(prok_ra, "Order", NArm = FALSE)
prok_ra_class = tax_glom(prok_ra, "Class", NArm = FALSE)
prok_ra_phyla = tax_glom(prok_ra, "Phylum", NArm = FALSE)
```

***
## Getting taxa below a selected abundance to show as _Other_ on the bar plot

This will merge your taxa with abundances below a threshold abundance to be shown as _Other_ category on the bar plot. Remember that you are creating a parallel phyloseq object for this. An alternative solution would be to use `tidyverse` package to `psmelt` your phyloseq object and use regular `ggplot2` functions. In this case `gghighlight` might be used.

You will need to create a function called `merge_low_abundance` before being able to group taxa. Errors while running the function are usually due to the `otu_table` organization and might require you to remove the transpose function `t()` on the third line of the function to make it work.

```
merge_low_abundance <- function(pobject, threshold=0.001){
   transformed <- transform_sample_counts(pobject, function(x) x/sum(x))
   otu.table <- as.data.frame(t(otu_table(transformed))) # if you get an error try to transpose you otu table
   otu.list <- row.names(otu.table[rowMeans(otu.table) < threshold,])
   merged <- merge_taxa(transformed, otu.list, 1)
 for (i in 1:dim(tax_table(merged))[1]){
  if (is.na(tax_table(merged)[i,2])){
  taxa_names(merged)[i] <- "Other"
  tax_table(merged)[i,1:7] <- "Other"}
 }
return(merged)
}
```

Now run the code and plot. Use the taxonomic level appropriate for your plot

```
prok_ra_dom_class <- merge_low_abundance(prok_ra_class, threshold=0.01) # merge Classes with less than 1% abundance)
```

<img src="https://user-images.githubusercontent.com/4457601/206917450-15a43aa5-7f77-4b17-88d0-7c84e2a139cb.png" alt="drawing" width="70%"/>

***
## Use a custom palette for your bar plot

This will give you the opportunity to use a custom palette for your bar plot. It is better used when you have a limited number of taxa to show (or you have merged low abundance taxa as described above) and you will need to use consistent colors for other type of plots. A comprehensive list of all the palettes available in R can be found [here](https://github.com/EmilHvitfeldt/r-color-palettes).

```
# assumes we are working with a phyloseq object where low abundance taxa have been merged in to a other category keeping the total number of taxa manageable.
length(table(tax_table(prok_ra_dom_class)[,"Class"])) # Get the total number of taxa

CustomPalette <- palette(brewer.pal(n = 11, name = "RdYlGn")) # Change the palette and number of steps accordingly. For more than 11 color switch to ColorRamp

# Plot with the new colors
plot_bar(prok_ra_dom_class, fill="Order", x="station") +

scale_fill_manual(values = CustomPalette) +
scale_y_continuous(labels=c(0,25,50,75,100)) +

labs(x="",
     y="Relative Abundance (%)",
     fill="Order") +

theme_glab(base_size = 18) + 
theme(legend.position = "right")
```

<img src="https://user-images.githubusercontent.com/4457601/206917599-1f498b65-9fa8-44bf-919b-224f4aae8371.png" width="70%"/>

