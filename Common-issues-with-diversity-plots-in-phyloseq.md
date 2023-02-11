Here a list of snippets used to solve common issues with diversity plots while using the _phyloseq_ package.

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

>N.B. In this example my plot size is `width=12 height=8`, and so the `base_size` of the theme needs to be increased to 20. Change it accordingly to your plot size.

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

***
# Ordination plots
## Additional libraries

Additional libraries for multivariate ordination diversity plots include:
```
library(vegan)
library(microbiome)
library(ggrepel)
```

## Basic code for a ready to publish ordination plots

>N.B. In this example my plot size is `width=12 height=8`, and so the `base_size` of the theme needs to be increased to 20. Change it accordingly to your plot size. Remember that all the aesthetics (color, size, fill, shapes) and axis labels (Sampling Area in this example) need to be changed to match your `sample_data` variable names.

```
plot_ordination(prok_ra, bac_pcoa_w, type = "samples") +

    geom_point(aes(fill=area), shape=21, size=5) +
    geom_text_repel(aes(label=station), color="#666666") +

    scale_fill_discrete(labels = c("Baia Terranova", "Ross Sea")) +
    
    labs(fill = "Sampling area",
        caption = 'Giovannelli Lab / @d_giovannelli') + 

    theme_glab(base_size = 20) +
    coord_fixed(sqrt(evals_w[2] / evals_w[1]))
```
<img src="https://user-images.githubusercontent.com/4457601/206922625-1e201fc3-da22-487e-ae8f-a25da0b6a395.png" width="70%"/>

## Plotting ellipses and centroids for each group (ggplot method)

```
# Pure phyloseq solution
plot_ordination(prok_ra, prok_ord, type = "samples") +

    geom_point(aes(fill=area), shape=21, size=5) +
    stat_ellipse(aes(color=area), type="norm", linetype=2 , show.legend=FALSE, level=0.95) +
    stat_stars(aes(color=area),geom="segment", show.legend=FALSE, alpha=0.2)+

    scale_fill_discrete(labels = c("Baia Terranova", "Ross Sea")) +
    scale_color_discrete(labels = c("Baia Terranova", "Ross Sea")) +
    
    labs(fill = "Sampling area",
         color = "95% confidence interval",
        caption = 'Giovannelli Lab / @d_giovannelli') + 

    theme_glab(base_size = 20) +
    coord_fixed(sqrt(evals_w[2] / evals_w[1]))
```

<img src="https://user-images.githubusercontent.com/4457601/206925790-dde44d47-f535-4a26-b0f1-6c8b4d0bf7ac.png" width="70%"/>

## Plotting ellipses and centroids for each group  (galt method) - preferred

This is the preferred way to accomplish this in the lab. Requires the `ggalt` library. The results gives you the centroid of each group and the bounding boxes similar to the `ordihull` command in `vegan`.

```
library(ggalt)
```
```
# With ggalt - preferred methods for adding centroids and bouding boxes similar to ordihull in vegan
plot_ordination(prok_ra, prok_ord, type = "samples") +

    geom_point(aes(fill=area), shape=21, size=5) +
    stat_conf_ellipse(aes(color=area), linetype=2 , show.legend=FALSE, level=0.95) +
    stat_stars(aes(color=area), geom="segment", show.legend=FALSE, alpha=0.2)+
    geom_encircle(aes(fill=area), alpha=0.1, s_shape=1, expand=0, show.legend=FALSE) +

    scale_fill_discrete(labels = c("Baia Terranova", "Ross Sea")) +
   scale_color_discrete(labels = c("Baia Terranova", "Ross Sea")) +
    
    labs(fill = "Sampling area",
         color = "95% confidence interval",
        caption = 'Giovannelli Lab / @d_giovannelli') + 

    theme_glab(base_size = 20) +
    coord_fixed(sqrt(evals_w[2] / evals_w[1]))
```

<img src="https://user-images.githubusercontent.com/4457601/206925915-9d9ded75-4feb-4ae0-b09c-6af2d33f2fc2.png" width="70%"/>

## Plotting vector fitting onto phyloseq ordination

This assumes you have a `phyloseq` ordination called prok_ord as above and an environmental fitting object of the class `envifit` from `vegan` called `env_fitting`.

```
## Extract the vectors to be plotted
env.scrs <- as.data.frame(scores(env_fitting, display = "vectors"))
env.scrs <- cbind(env.scrs, variable = rownames(env.scrs))

env.scrs <- cbind(env.scrs, pval = env_fitting$vectors$pvals) # add pvalues to dataframe
sig.env.scrs <- subset(env.scrs, pval<=0.05) #subset data to show variables significant at 0.05. change to the wanted value

plot_ordination(prok_ra, bac_pcoa_w, type = "samples") +

    geom_point(aes(fill=area), shape=21, size=5) +
    geom_text_repel(aes(label=station), color="#666666") +

     coord_fixed() + ## need aspect ratio of 1!

    geom_segment(data = sig.env.scrs,
               aes(x = 0, xend = Axis.1, y = 0, yend = Axis.2),
               arrow = arrow(length = unit(0.25, "cm")), colour = "grey") +
    geom_text_repel(data = sig.env.scrs, aes(x = Axis.1, y = Axis.2, label = variable),
            size = 4, color="#333333")+

    scale_fill_discrete(labels = c("Baia Terranova", "Ross Sea")) +
    
    labs(fill = "Sampling area",
        caption = 'Giovannelli Lab / @d_giovannelli') + 

    theme_glab(base_size = 20) +
    coord_fixed(sqrt(evals_w[2] / evals_w[1]))
```

<img src="https://user-images.githubusercontent.com/4457601/206929705-8a862131-a5d5-46ae-972e-8fca11ff5f29.png" width="70%"/>

If the arrows are too long compared to the scatter of the sites, you can just scale down their coordinates, directly in the plot by dividing the xend and yend coordinates for the arrows and the labels by the same value.
```

## Plotting GAM isosurface lines onto phyloseq ordination

This assumes you have a `phyloseq` ordination called prok_ord as above and want to plot a variable called `var1` from you `env_dataset`. The method is adapted from [Chris Chizinski website](https://chrischizinski.github.io/rstats/ordisurf/).