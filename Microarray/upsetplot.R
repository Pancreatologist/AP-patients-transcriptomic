 #upset plot from limma package
# remove genes not signif. in any contrast
results <- results[rowSums(abs(results)) > 0, ]
# calculate the intersection between the differentially expressed gene sets
m <- make_comb_mat(abs(results), mode = "intersect")
# exclude self-intersects (total # of diff. genes will be displayed separately)
m <- m[comb_degree(m) > 1]
(ss <- set_size(m))
(cs <- comb_size(m))
ht <- UpSet(m, pt_size = unit(5, "mm"),lwd = 3,
            set_order = colnames(m),
            comb_col = "#0000FF",bg_pt_col = "#CCCCFF",
            comb_order = order(comb_degree(m)),
            top_annotation = HeatmapAnnotation(
              "Intersect diff. genes" = anno_barplot( 
                cs, 
                ylim = c(0, max(cs)*1.1),
                border = FALSE, 
                gp = gpar(fill = "black"), 
                height = unit(4, "cm")
              ), 
              annotation_name_side = "left", 
              annotation_name_rot = 90),
            right_annotation = HeatmapAnnotation(
              which = "row",
              "Total" = anno_barplot(
                ss, 
                ylim = c(0, max(ss)*1.1),
                border = FALSE, 
                gp = gpar(fill = "black"), 
                width = unit(4, "cm")
              )
            ),
            column_title = "Intersection between contrasts"
)
ht = draw(ht)
od = column_order(ht)
rod = row_order(ht)
decorate_annotation("Intersect diff. genes", {
  grid.text(cs[od], 
            x = seq_along(cs), 
            y = unit(cs[od], "native") + unit(2, "pt"), 
            default.units = "native", just = c("center", "bottom"), 
            gp = gpar(fontsize = 14, col = "#404040"))
})
decorate_annotation("Total", {
  grid.text(ss[rod], 
            x = unit(ss[rod], "native") + unit(20, "pt"), 
            y = rev(seq_along(ss)), 
            default.units = "native", just = c("right", "bottom"), 
            gp = gpar(fontsize = 14, col = "#404040"))
})
