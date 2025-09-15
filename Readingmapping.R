plot_gene_coverage <- function(excel_file,
                               modules_list,
                               coverage_color = "#37c2e1",
                               background_color = "#cdeaf8",
                               show_module_labels = TRUE,
                               vline_positions = NULL,
                               plot_heights = c(1, 4),
                               save_plot = FALSE,
                               output_file = "gene_coverage_plot.pdf",
                               width = 12,
                               height = 8,
                               xlim_range = NULL,
                               focus_modules = FALSE,
                               focus_padding = 50) {
  
  # 读取数据
  df <- readxl::read_excel(excel_file)
  colnames(df)[1:2] <- c("position", "reads")
  df$position <- as.numeric(gsub("[^0-9]", "", df$position))
  
  # 创建基因模块数据框
  gene_df <- do.call(rbind, lapply(modules_list, function(m) {
    data.frame(name = m$name,
               start = m$start,
               end = m$end,
               stringsAsFactors = FALSE)
  }))
  
  # 设置聚焦区域
  if (focus_modules) {
    first_start <- min(gene_df$start)
    last_end <- max(gene_df$end)
    xlim_range <- c(first_start - focus_padding, last_end + focus_padding)
  } else if (is.null(xlim_range)) {
    xlim_range <- c(0, max(df$position) + 5)
  }
  
  # 设置垂直线位置
  if (is.null(vline_positions)) {
    vline_positions <- unique(c(gene_df$start, gene_df$end))
  } else {
    vline_positions <- unique(c(gene_df$start, gene_df$end, vline_positions))
  }
  
  # 覆盖图
  p1 <- ggplot2::ggplot(df, ggplot2::aes(x = position, y = reads)) +
    ggplot2::geom_area(fill = coverage_color, alpha = 0.9) +
    ggplot2::geom_vline(xintercept = vline_positions, 
                        linetype = "dashed", color = "black") +
    ggplot2::theme_minimal(base_size = 14) +
    ggplot2::labs(y = "reads ≤ 50nt", x = "Position") +
    ggplot2::scale_x_continuous(limits = xlim_range, expand = c(0,0)) +
    ggplot2::theme(panel.grid = element_blank(),
                   axis.title.x = element_text(size = 14),
                   panel.background = ggplot2::element_rect(fill = background_color, color = NA),
                   axis.line = ggplot2::element_line(color = "black"))
  
  # 基因结构图
  p2 <- ggplot2::ggplot() +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = max(df$position), y = 0, yend = 0),
                          arrow = ggplot2::arrow(length = ggplot2::unit(0.3, "cm"), type = "open")) +
    ggplot2::geom_rect(data = gene_df,
                       ggplot2::aes(xmin = start, xmax = end, ymin = -0.2, ymax = 0.2, fill = name),
                       color = "black") +
    ggplot2::scale_fill_manual(values = c("repeat" = "#f13543", "spacer" = "#64699a")) +
    ggplot2::scale_x_continuous(limits = xlim_range, expand = c(0,0)) +
    ggplot2::theme_void() +
    ggplot2::theme(legend.position = "top")
  
  # 添加模块标签
  if (show_module_labels) {
    p2 <- p2 + ggplot2::geom_text(
      data = gene_df,
      ggplot2::aes(x = (start + end)/2, y = 0, label = name),
      color = "white", fontface = "bold", size = 4
    )
  }
  
  # 对齐宽度
  p1_grob <- ggplot2::ggplotGrob(p1)
  p2_grob <- ggplot2::ggplotGrob(p2)
  maxWidth <- grid::unit.pmax(p1_grob$widths, p2_grob$widths)
  p1_grob$widths <- maxWidth
  p2_grob$widths <- maxWidth
  
  # 合并上下图
  combined_plot <- gridExtra::grid.arrange(p2_grob, p1_grob, heights = plot_heights)
  
  # 保存或返回
  if (save_plot) {
    ggplot2::ggsave(output_file, combined_plot, width = width, height = height)
    message("Plot saved to: ", output_file)
  } else {
    return(combined_plot)
  }
}