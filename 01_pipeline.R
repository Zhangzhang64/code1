DATA_ROOT <- ""
cli <- commandArgs(trailingOnly = TRUE)
if (length(cli) && nzchar(cli[1])) DATA_ROOT <- cli[1]

a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
here <- if (length(a)) dirname(normalizePath(sub("^--file=", "", a))) else getwd()
for (f in list.files(file.path(here, "R"), pattern = "[.]R$", full.names = TRUE)) source(f)
if (file.exists(file.path(here, "..", "..", "..", "scripts", "mc_trace.R")))
  source(file.path(here, "..", "..", "..", "scripts", "mc_trace.R"))
suppressMessages(library(dplyr))

manifest <- aging_discover(DATA_ROOT)

spec <- aging_read_spec(file.path(here, "spec"), manifest)
built <- aging_build(spec, manifest, out_dir = here)
panel <- built
panel$uid <- paste(panel$study, panel$pid, sep = "_")

panel <- panel %>%
  mutate(
    walk_speed_mps = ifelse(!is.na(walk_time_sec) & walk_time_sec > 0, 2.5 / walk_time_sec, NA_real_),
    low_grip = ifelse(is.na(grip_kg) | is.na(female), NA_integer_,
                      as.integer((female == 0 & grip_kg < 28) | (female == 1 & grip_kg < 18))),
    low_chair = ifelse(is.na(chair5_sec), NA_integer_, as.integer(chair5_sec >= 12)),
    low_walk = ifelse(is.na(walk_speed_mps), NA_integer_, as.integer(walk_speed_mps < 1.0)),
    sarc_possible = ifelse(is.na(low_grip) & is.na(low_chair) & is.na(low_walk), NA_integer_,
                           as.integer(rowSums(cbind(low_grip, low_chair, low_walk) == 1, na.rm = TRUE) > 0)),
    sleep_short = ifelse(is.na(sleep_hours), NA_integer_, as.integer(sleep_hours < 6)),
    sleep_long = ifelse(is.na(sleep_hours), NA_integer_, as.integer(sleep_hours > 8)),
    sleep_cat = ifelse(is.na(sleep_hours), NA_integer_,
                       ifelse(sleep_hours < 6, 1L, ifelse(sleep_hours <= 8, 2L, 3L))),
    nap_any = ifelse(is.na(nap_min), NA_integer_, as.integer(nap_min > 0)),
    restless_often = ifelse(is.na(restless), NA_integer_, as.integer(restless >= 3)),
    age60plus = ifelse(is.na(age), NA_integer_, as.integer(age >= 60))
  )

labs <- c(walk_speed_mps = "步速（m/s，2.5米/时间）", low_grip = "低握力（男<28/女<18kg）",
          low_chair = "起坐慢（5次≥12秒）", low_walk = "步速慢（<1.0 m/s）",
          sarc_possible = "可能肌少症（AWGS 2019）", sleep_short = "短睡（<6小时）",
          sleep_long = "长睡（>8小时）", sleep_cat = "睡眠时长分类", nap_any = "有午睡",
          restless_often = "睡眠不宁频繁（≥3）", age60plus = "年龄≥60岁")
for (nm in names(labs)) attr(panel[[nm]], "label") <- labs[[nm]]

if (exists("mc_checkpoint")) {
  panel <- mc_checkpoint(panel, "纳入：CHARLS 2011/2013/2015 主分析人-波", id = "uid")
  panel <- mc_checkpoint(panel, "按人去重：CHARLS 2011/2013/2015", id = "pid")
}

aging_save(panel, here, name = "charls_sarc_sleep_2011_2015", spec = spec,
           conflicts = attr(built, "conflicts"), source = attr(built, "source"),
           extract_log = attr(built, "build_log"), dta = TRUE)

spec18 <- aging_read_spec(file.path(here, "spec2018"), manifest)
built18 <- aging_build(spec18, manifest, out_dir = here)
p18 <- built18
p18$uid <- paste(p18$study, p18$pid, sep = "_")
p18$nap_min[p18$nap_min >= 999] <- NA_integer_
p18 <- p18 %>%
  mutate(
    sleep_short = ifelse(is.na(sleep_hours), NA_integer_, as.integer(sleep_hours < 6)),
    sleep_long = ifelse(is.na(sleep_hours), NA_integer_, as.integer(sleep_hours > 8)),
    sleep_cat = ifelse(is.na(sleep_hours), NA_integer_,
                       ifelse(sleep_hours < 6, 1L, ifelse(sleep_hours <= 8, 2L, 3L))),
    nap_any = ifelse(is.na(nap_min), NA_integer_, as.integer(nap_min > 0)),
    restless_often = ifelse(is.na(restless), NA_integer_, as.integer(restless >= 3)),
    age60plus = ifelse(is.na(age), NA_integer_, as.integer(age >= 60))
  )
labs18 <- c(sleep_short = "短睡（<6小时）", sleep_long = "长睡（>8小时）",
            sleep_cat = "睡眠时长分类", nap_any = "有午睡",
            restless_often = "睡眠不宁频繁（≥3）", age60plus = "年龄≥60岁")
for (nm in names(labs18)) attr(p18[[nm]], "label") <- labs18[[nm]]

if (exists("mc_checkpoint")) {
  p18 <- mc_checkpoint(p18, "纳入：CHARLS 2018 睡眠扩展（独立表）", id = "pid", side = TRUE)
}

aging_save(p18, here, name = "charls_sleep_2018", spec = spec18,
           conflicts = attr(built18, "conflicts"), source = attr(built18, "source"),
           extract_log = attr(built18, "build_log"), dta = TRUE)

cat("🎯 PIPELINE_DONE\n")
