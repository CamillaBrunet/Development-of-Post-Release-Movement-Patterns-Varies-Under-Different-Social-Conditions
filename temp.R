mod <- fit.maxdist
residuals(mod)[,1]

foo <- mod$data

foo$res <- residuals(mod)[,1]
head(foo)
table(foo$group)
gridExtra::grid.arrange(
  ggplot() +
    geom_point(data  = foo|> filter(group ==  1), aes(x = day_count, y = res), size = 1.3, color = "steelblue") +
    theme_bw(),
  ggplot() +
    geom_point(data  = foo|> filter(group ==  2), aes(x = day_count, y = res), size = 1.3, color = "green") +
    theme_bw(),
  ggplot() +
    geom_point(data  = foo|> filter(group ==  3), aes(x = day_count, y = res), size = 1.3, color = "red") +
    theme_bw(),
  ggplot() +
    geom_point(data  = foo|> filter(group ==  4), aes(x = day_count, y = res), size = 1.3, color = "steelblue") +
    theme_bw(), ncol = 2)

fit.dir <- readRDS("Data/fit_exp_index_20250820.rds")

mod <- fit.dir
s(x, by  = gr, k = )#
gp(x, by = gr, k = 3)