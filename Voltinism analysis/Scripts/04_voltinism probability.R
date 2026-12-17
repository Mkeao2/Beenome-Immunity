

#make year variable
filtered_obs$year<-year(filtered_obs$eventDate)

#make week variable
filtered_obs$week <- week(filtered_obs$eventDate)


#pull out one species to test
xylocopa <- filtered_obs %>%
  filter(species == "Xylocopa sonorina") %>%
  filter(!is.na(week), !is.na(year))

xylocopa_weekly <- xylocopa %>%
  count(year, week, name = "n") %>%
  arrange(year, week)

xylocopa_expanded <- xylocopa_weekly %>%
  uncount(n)


#look at histogram to make hypotheses
ggplot(xylocopa, aes(x = week)) +
  geom_histogram(binwidth = 1) +
  scale_x_continuous(breaks = seq(0, 52, 4)) +
  labs(
    x = "Week",
    y = "Number of observations",
    title = "Xylocopa sonorinia — weekly observations"
  ) +
  theme_classic()


#gaussian mixture model assuming equal split between groups, means of week 15 and week 28, and sigma of 1

set.seed(123)
xylocopa_mix2 <- normalmixEM(
  xylocopa_expanded$week,
  lambda = 0.5,
  mu = c(15, 28),
  sigma = 1
)

summary(xylocopa_mix2)

xylocopa_mix2$mu
xylocopa_mix2$sigma
xylocopa_mix2$lambda

#density plot of distributions
plot(xylocopa_mix2, which = 2)

#make data frame with posterior probability of each data point belonging to each flight period
xylocopa_post <- as.data.frame(xylocopa_mix2$posterior)


#add year and week to data set of posterior probabilities for each observation belonging to each flight period
xylocopa_post$year <- xylocopa_expanded$year
xylocopa_post$week <- xylocopa_expanded$week


#filter to only observations with high probability of belonging to second flight period
xylocopa_second <- xylocopa_post %>%
  filter(comp.2 > 0.999)


xylocopa_week_summary <- xylocopa_post %>%
  group_by(week) %>%
  summarise(
    n = n(),
    mean_comp1 = mean(comp.1),
    mean_comp2 = mean(comp.2),
    min_comp2 = min(comp.2),
    max_comp2 = max(comp.2)
  ) %>%
  arrange(week)

xylocopa_week_summary










