#Global merge simulation - analysis of results - example with results from 'globalmergeP60.R'
library(tidyverse)
globalmergeP60 <- bind_rows(globalmergeP60, .id = "data_number")
globalmergeP60$merge_total = globalmergeP60$mode_time + globalmergeP60$merge_time

boxplot(ARI ~ model, data = globalmergeP60)

globalmergeP60 %>%
  group_by(model) %>%
  dplyr::reframe(x = quantile(total_time, c(0.25, 0.5, 0.75), na.rm = TRUE), q = c(0.25, 0.5, 0.75))

#Once all datasets of the simulation has been formatted as above eg. 'globalmergeP60.R', 'globalmergeP80.R', 'globalmergeP120.R', 'globalmergeP180.R'
#To make line plots comparing par and shard

globalmergeP60$P <- 60
globalmergeP80$P <- 80
globalmergeP120$P <- 120
globalmergeP200$P <- 200

globalmergeP <- bind_rows(globalmergeP60, globalmergeP80, globalmergeP120, globalmergeP200)

plottingP <- globalmergeP %>% group_by(P, model) %>%
  filter(!is.na(total_time)) %>% 
  filter(model != "shuffle1") %>% # Remove rows where model = shuffle1
  mutate(model = ifelse(model == "shuffle2", "shard", model)) %>%
  summarise(mean_time = mean(total_time), sd_time =sd(total_time)) %>%
  mutate(lower.ci = mean_time - 1.96 * sd_time / sqrt(25), upper.ci = mean_time + 1.96* sd_time/ sqrt(25))

ggplot() +
  geom_line(data=plottingP, aes(x=P, y=`mean_time`, group=model, color = model)) +
  theme_bw() +
  geom_ribbon(data=plottingP, aes(ymin=lower.ci, ymax=upper.ci, x = P, group = model, fill = model), alpha = 0.25) +
  scale_x_continuous(breaks = seq(60, 200, 120, 200))

ggsave("globalmergePlines.png", width = 4, height = 3)

