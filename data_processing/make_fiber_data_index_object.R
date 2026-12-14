library(Hmisc)
library(dplyr)
library(gtsummary)
library(mice)
library(glmnet)
library(flextable)
library(dietaryindex)
library(survival)

AllMetdataFiber <- readRDS("data/gu_survey_cohort.RDS")

cat(sprintf("Diet-index analyses use AllMetdataFiber: %d patients, %d PFS events\n",
            nrow(AllMetdataFiber), sum(AllMetdataFiber$pod_status)))

# ----------------------------------------------------------------------------------
# B. DIET-QUALITY INDEX FUNCTIONS (2007 HARVARD/WILLETT FFQ)
#    (version 2026-11-01, after an independent review)
# ----------------------------------------------------------------------------------
# HOW THE FFQ RESPONSES ARE CODED IN THE CHANNING FILE (verified on this dataset)
# ---------------------------------------------------------------------------------
# The 2007 form prints between 6 and 10 response options per food item, and lists
# "Never" and "Less than once per month" as SEPARATE options. In the Channing file:
#   code 1 .. n   = the printed options in order (1 = Never, 2 = Less than once
#                   per month, 3 = 1-3 per month, 4 = 1 per week, 5 = 2-4 per week,
#                   6 = 5-6 per week, 7 = 1 per day, 8 = 2-3 per day,
#                   9 = 4-5 per day, 10 = 6+ per day), truncated at the item's
#                   top option, which is open-ended ("1 or more per day", etc.)
#   code n + 1    = item left blank;  NA = item missing.  Both are counted as never
#                   consumed, as stated in the Methods and as Channing does.
# Evidence (see validate_ffq_coding()):
#   * nblank equals [number of items coded n+1] + [number of NA items] for every
#     participant (161 frequency items; record 8, all blank, has nblank = 161);
#   * no item ever exceeds code n+1, and 156 of 161 items reach exactly n+1;
#   * with these weights, Channing's own nutrient totals are reproduced from the
#     item responses (alcohol R^2 = 0.9998: 14.0 g per beer, 15.6 g per glass of
#     red wine; caffeine R^2 = 0.999; lactose R^2 = 0.98: ~12 g per glass of milk).
# Frequency weights (servings/day) are Harvard's standard values; "Less than once
# per month" = 0.5/month, which gave the best fit to Channing's alcohol totals.
# ----------------------------------------------------------------------------------

# ----------------------------------------------------------------------------------
# 1. FFQ ITEMS: number of printed response options (transcribed from the 2007 form)
# ----------------------------------------------------------------------------------
FFQ_N_OPTIONS <- c(
  # Dairy (questionnaire p.3-5)
  skim.kids = 9, milk2 = 9, milk = 9, soymilk.fort = 9, cream = 8, cof.wht = 8,
  yog.fr.nonfat = 8, ice.cr = 8, yog = 8, yog.plain = 8, cot.ch = 8, cr.ch = 8,
  oth.ch = 8, bu = 9, t.bu.can.lol = 9, margarine = 9,
  # Fruits (p.5-6)
  raisgrp = 8, prun = 7, prun.j = 8, ban = 8, cant = 9, avocado = 8, a.sce = 7,
  apple = 9, a.j = 8, orang = 9, o.j.calc = 8, o.j = 8, grfrt = 9, grfrt.j = 8,
  oth.f.j = 8, straw = 7, blue = 6, peaches = 7, apricot = 6,
  # Vegetables (p.7-8)
  tom = 7, tom.j = 8, tom.s = 6, salsa = 8, tofu = 8, st.beans = 6, broc = 7,
  cabb.cole = 7, caul = 7, brusl = 7, carrot.r = 8, carrot.c = 8, corn = 7,
  peas = 7, mix.veg = 7, beans = 7, yel.sqs = 7, zuke = 7, swt.pot = 7,
  spin.ckd = 7, spin.raw = 7, kale = 7, ice.let = 8, rom.let = 8, celery = 8,
  peppers = 7, onions = 7, onions1 = 7,
  # Eggs, meat, fish (p.9-10)
  egg.beat = 8, eggs.omega = 8, eggs = 8, bacon = 7, chix.no.sand = 6,
  chix.sk = 8, chix.no = 8, hotdog = 8, chix.dog = 8, bologna = 6, proc.mts = 8,
  xtrlean.hamburg = 7, hamb = 7, sand.bf.ham = 7, pork = 7, beef02 = 7,
  liver = 6, chix.liver = 6, tuna = 8, fr.fish.kids = 7, shrimp.ckd = 7,
  dk.fish = 7, oth.fish = 7,
  # Cereals, breads, starches (p.11-12)
  cold.cereal = 9, oatmeal.bran = 9, ckd.cer = 9, wh.br = 10, rye.br = 10,
  dk.br = 10, eng.muff = 8, muff = 8, br.rice = 8, wh.rice = 8, pasta = 8,
  tortillas = 9, grain = 8, pancak = 8, ff.pot = 7, pot = 8, pot.chip = 8,
  crax = 9, pizza = 8,
  # Beverages (p.13-14)
  localcaf = 9, localno = 9, coke = 9, oth.carb = 9, punch = 9, beer = 10,
  beer.lite = 10, r.wine = 10, w.wine = 10, liq = 10, h2o = 10, herb.tea = 10,
  tea = 10, decaf = 10, coff = 10, coffdrink = 10,
  # Sweets, baked goods, miscellaneous (p.14-17)
  choc = 9, choc.dark = 9, candy_and_nuts = 9, candy = 9, jam = 9, p.bu = 9,
  popc.ff.lt = 8, popc = 8, pretzel = 8, coox.nofat = 9, choc.chip.cookie = 9,
  coox.home.cc = 9, brownie = 8, donut = 9, cake.home = 7, cake.comm = 7,
  pie.home = 7, pie.comm = 7, s.roll.lf = 8, s.roll.c = 8, s.roll.h = 8,
  nuts = 8, walnuts = 8, oth.nuts = 8, brkfast.bars = 8, gluc.bar = 8,
  zone.bar = 8, oat.bran = 8, bran = 8, wh.germ = 8, chow = 7, catsup = 8,
  s.shake = 10, splenda = 10, nutrasweet = 10, garlic2 = 10, mayo.d = 8,
  mayo = 8, o_and_v = 9, olive.oil = 10
)

# Standard Harvard weights by option position (servings/day):
#   Never, <1/mo, 1-3/mo, 1/wk, 2-4/wk, 5-6/wk, 1/d, 2-3/d, 4-5/d, 6+/d.
# Open-ended top options take the weight of the matching closed option:
#   "5 or more per week" = 0.8, "1 or more per day" = 1, "2 or more per day" = 2.5,
#   "4 or more per day" = 4.5. (Fewer than 1% of responses fall in these.)
FFQ_FREQ_WEIGHTS <- c(0, 0.5 / 30, 0.07, 0.14, 0.43, 0.80, 1, 2.5, 4.5, 6)
# Liver items have their own scale: Never, <1/mo, 1/mo, 2-3/mo, 1/wk, 2+/wk
FFQ_LIVER_WEIGHTS <- c(0, 0.5 / 30, 1 / 30, 2.5 / 30, 0.14, 0.43)

ffq_code_to_servings <- function(code, item) {
  n <- FFQ_N_OPTIONS[[item]]
  w <- if (item %in% c("liver", "chix.liver")) FFQ_LIVER_WEIGHTS else FFQ_FREQ_WEIGHTS[seq_len(n)]
  code <- suppressWarnings(as.integer(round(as.numeric(code))))
  bad <- !is.na(code) & (code < 1L | code > n + 1L)
  if (any(bad)) stop("Item '", item, "': response code(s) outside 1..", n + 1,
                     " - check the FFQ item coding before computing indices.")
  out <- numeric(length(code))                      # NA and blank (n+1) -> 0
  ok <- !is.na(code) & code <= n
  out[ok] <- w[code[ok]]
  out
}

ffq_column <- function(df, item) {
  if (item == "bran" && "bran.1" %in% names(df)) "bran.1" else item
}

# Adds one column per item: srv_<item> (servings/day; dots replaced by "_")
add_item_servings <- function(df) {
  cols <- vapply(names(FFQ_N_OPTIONS), function(it) ffq_column(df, it), "")
  missing_items <- setdiff(cols, names(df))
  if (length(missing_items)) stop("FFQ items not found in data: ", paste(missing_items, collapse = ", "))
  for (it in names(FFQ_N_OPTIONS)) {
    df[[paste0("srv_", gsub(".", "_", it, fixed = TRUE))]] <- ffq_code_to_servings(df[[cols[[it]]]], it)
  }
  df
}

srv <- function(df, items) {          # row sums of item servings
  cols <- paste0("srv_", gsub(".", "_", items, fixed = TRUE))
  rowSums(as.matrix(df[, cols, drop = FALSE]))
}

# ----------------------------------------------------------------------------------
# 2. FOOD GROUPS (servings/day; one serving = the portion printed on the form)
# ----------------------------------------------------------------------------------
FG_ITEMS <- list(
  veg         = c("tom", "tom.j", "tom.s", "st.beans", "broc", "cabb.cole", "caul",
                  "brusl", "carrot.r", "carrot.c", "corn", "peas", "mix.veg",
                  "yel.sqs", "zuke", "swt.pot", "spin.ckd", "spin.raw", "kale",
                  "ice.let", "rom.let", "celery", "peppers", "onions", "onions1"),
  whole_fruit = c("raisgrp", "prun", "ban", "cant", "avocado", "a.sce", "apple",
                  "orang", "grfrt", "straw", "blue", "peaches", "apricot"),
  juice       = c("prun.j", "a.j", "o.j", "o.j.calc", "grfrt.j", "oth.f.j"),
  ssb         = c("coke", "oth.carb", "punch"),
  nuts        = c("nuts", "walnuts", "oth.nuts", "p.bu"),
  legumes     = c("beans", "tofu"),
  red_meat    = c("bacon", "hotdog", "bologna", "proc.mts", "xtrlean.hamburg", "hamb",
                  "sand.bf.ham", "pork", "beef02", "liver"),
  poultry     = c("chix.no.sand", "chix.sk", "chix.no", "chix.dog", "chix.liver"),
  fish        = c("tuna", "fr.fish.kids", "shrimp.ckd", "dk.fish", "oth.fish"),
  eggs        = c("egg.beat", "eggs.omega", "eggs"),
  potatoes    = c("ff.pot", "pot"),
  alcohol_drinks = c("beer", "beer.lite", "r.wine", "w.wine", "liq")
)

calculate_food_groups <- function(df) {
  df <- add_item_servings(df)
  df$veg_servings         <- srv(df, FG_ITEMS$veg)
  df$fruit_servings       <- srv(df, FG_ITEMS$whole_fruit)
  df$fruit_juice_servings <- srv(df, FG_ITEMS$juice)          # small glass (~6 oz)
  df$ssb_servings         <- srv(df, FG_ITEMS$ssb)            # FFQ servings
  # in 8-oz servings: the form sets carbonated drinks at 12 oz; punch, lemonade and
  # sugared iced tea are "1 glass, bottle, can" (taken as one 8-oz glass)
  df$ssb_8oz_servings     <- 1.5 * srv(df, c("coke", "oth.carb")) + srv(df, "punch")
  df$nut_servings         <- srv(df, FG_ITEMS$nuts)
  df$legume_servings      <- srv(df, FG_ITEMS$legumes)
  df$red_meat_servings    <- srv(df, FG_ITEMS$red_meat)
  df$poultry_servings     <- srv(df, FG_ITEMS$poultry)
  df$fish_servings        <- srv(df, FG_ITEMS$fish)
  df$egg_servings         <- srv(df, FG_ITEMS$eggs)
  df$potato_servings      <- srv(df, FG_ITEMS$potatoes)
  df$wholegrain_oz_eq     <- df$whgrn / 16                     # Channing whole-grain grams
  # Salad dressing counted as oil-based in proportion to the dressing types ticked
  # (olive oil or other vegetable oil vs nonfat or low fat); none ticked = regular,
  # oil-based dressing
  ty <- do.call(cbind, lapply(c(nofat = "dress.nofat", lofat = "dress.lofat", olive = "dress.olive",
                                other = "dress.other"),
                              function(v) if (v %in% names(df)) as.numeric(df[[v]] %in% 1) else rep(0, nrow(df))))
  n_ty <- rowSums(ty)
  df$srv_o_and_v_oil <- df$srv_o_and_v * ifelse(n_ty == 0, 1, (ty[, "olive"] + ty[, "other"]) / pmax(n_ty, 1))
  df
}

# ----------------------------------------------------------------------------------
# 3. NUTRIENT INPUTS SHARED BY SEVERAL INDICES
# ----------------------------------------------------------------------------------
# Long-chain n-3 from FOODS (AHEI-2010 is a food-based score). In the Channing file
# f205 + f226 include fish-oil supplements; omega_wo is Channing's EPA + DHA without
# supplements (it equals f205 + f226 in every non-user of fish oil).
food_epa_dha_mg <- function(df) {
  if (!"omega_wo" %in% names(df)) stop("Column 'omega_wo' (EPA + DHA without supplements, g) not found.")
  1000 * df$omega_wo
}

# ----------------------------------------------------------------------------------
# 4. AHEI-2010 (Chiuve et al., J Nutr 2012) via dietaryindex::AHEI()
# ----------------------------------------------------------------------------------
calculate_AHEI <- function(df) {
  ahei_body <- gsub("\\s", "", paste(deparse(body(dietaryindex::AHEI)), collapse = ""))
  sodium_adjusted_inside <- grepl("SODIUM_SERV_AHEI/(TOTALKCAL_AHEI/2000)", ahei_body, fixed = TRUE)
  inp <- data.frame(
    RESPONDENTID           = df$record_id,
    GENDER                 = as.numeric(df$sex),                    # 1 = male, 2 = female
    TOTALKCAL_AHEI         = df$calor,
    VEG_SERV_AHEI          = df$veg_servings,                       # excl. potatoes, legumes
    FRT_SERV_AHEI          = df$fruit_servings,                     # whole fruit, no juice
    WGRAIN_SERV_AHEI       = df$whgrn,                              # g/day
    NUTSLEG_SERV_AHEI      = df$nut_servings + df$legume_servings,
    N3FAT_SERV_AHEI        = food_epa_dha_mg(df),                   # mg/day, foods only
    PUFA_SERV_AHEI         = 100 * df$poly * 9 / df$calor,          # % energy
    # 1 AHEI serving = 8 oz (see ssb_8oz_servings); a "small glass" of juice is ~6 oz
    # (x0.75; consistent with the ~225 mg calcium per glass of calcium-fortified
    # orange juice in the Channing file)
    SSB_FRTJ_SERV_AHEI     = df$ssb_8oz_servings + 0.75 * df$fruit_juice_servings,
    REDPROC_MEAT_SERV_AHEI = df$red_meat_servings,
    TRANS_SERV_AHEI        = 100 * df$trn11 * 9 / df$calor,         # % energy
    # dietaryindex >= 2023-08 converts mg/day to mg per 2000 kcal internally; pass
    # raw mg/day so sodium is not energy-adjusted twice
    SODIUM_SERV_AHEI       = if (sodium_adjusted_inside) df$sodium else df$sodium * 2000 / df$calor,
    ALCOHOL_SERV_AHEI      = df$alco / 14                           # drinks/day (14 g)
  )
  res <- dietaryindex::AHEI(
    SERV_DATA = inp, RESPONDENTID = inp$RESPONDENTID, GENDER = inp$GENDER,
    TOTALKCAL_AHEI = inp$TOTALKCAL_AHEI, VEG_SERV_AHEI = inp$VEG_SERV_AHEI,
    FRT_SERV_AHEI = inp$FRT_SERV_AHEI, WGRAIN_SERV_AHEI = inp$WGRAIN_SERV_AHEI,
    NUTSLEG_SERV_AHEI = inp$NUTSLEG_SERV_AHEI, N3FAT_SERV_AHEI = inp$N3FAT_SERV_AHEI,
    PUFA_SERV_AHEI = inp$PUFA_SERV_AHEI, SSB_FRTJ_SERV_AHEI = inp$SSB_FRTJ_SERV_AHEI,
    REDPROC_MEAT_SERV_AHEI = inp$REDPROC_MEAT_SERV_AHEI, TRANS_SERV_AHEI = inp$TRANS_SERV_AHEI,
    SODIUM_SERV_AHEI = inp$SODIUM_SERV_AHEI, ALCOHOL_SERV_AHEI = inp$ALCOHOL_SERV_AHEI)
  res <- res %>% select(RESPONDENTID, AHEI = AHEI_ALL, AHEI_VEG:AHEI_ALCOHOL)
  df %>% left_join(res, by = c("record_id" = "RESPONDENTID"))
}

# ----------------------------------------------------------------------------------
# 5. HEI-2015 (Krebs-Smith et al., J Acad Nutr Diet 2018) via dietaryindex::HEI2015()
# ----------------------------------------------------------------------------------
# The Willett FFQ has no FPED linkage, so cup/oz equivalents are approximated from
# the portion printed for each item (a stated limitation in the Methods). Small raw
# portions use USDA gram weights: tomatoes 2 slices ~40 g (1 cup = 180 g), raw carrot
# 1/2 carrot ~30 g (128 g), peppers 3 slices ~30 g (149 g), onion 1 slice ~14 g
# (160 g), celery 2-3 sticks ~30 g (101 g).
HEI_CUP_EQ <- list(  # cup-equivalents per FFQ serving
  whole_fruit = c(raisgrp = 0.5, prun = 0.5, ban = 1, cant = 1, a.sce = 0.5, apple = 1,
                  orang = 1, grfrt = 0.5, straw = 0.5, blue = 0.5, peaches = 0.5, apricot = 0.5),
  juice       = c(prun.j = 0.75, a.j = 0.75, o.j = 0.75, o.j.calc = 0.75, grfrt.j = 0.75, oth.f.j = 0.75),
  # Total vegetables include potatoes, legumes and avocado (FPED/MyPlate groups)
  veg_other   = c(tom = 0.22, tom.j = 0.75, tom.s = 0.5, salsa = 0.25, st.beans = 0.5,
                  cabb.cole = 0.5, caul = 0.5, brusl = 0.5, carrot.r = 0.25, carrot.c = 0.5,
                  corn = 0.5, peas = 0.5, mix.veg = 0.5, yel.sqs = 0.5, zuke = 0.5,
                  swt.pot = 0.5, ice.let = 0.5, celery = 0.3, peppers = 0.2, onions = 0.1,
                  onions1 = 0.5, avocado = 0.5, pot = 1, ff.pot = 1),
  dark_green  = c(broc = 0.5, spin.ckd = 0.5, spin.raw = 0.5, kale = 0.5, rom.let = 0.5),
  legumes     = c(beans = 0.5),
  dairy       = c(skim.kids = 1, milk2 = 1, milk = 1, soymilk.fort = 1, yog = 1, yog.plain = 1,
                  yog.fr.nonfat = 0.5, ice.cr = 0.67, cot.ch = 0.25, oth.ch = 0.67, coffdrink = 1,
                  pizza = 0.75)                    # cheese on 2 slices of pizza
)
HEI_OZ_EQ <- list(   # ounce-equivalents per FFQ serving
  meat_poultry_eggs = c(bacon = 0.5, hotdog = 1.5, bologna = 2, proc.mts = 2,
                        xtrlean.hamburg = 3, hamb = 3, sand.bf.ham = 2, pork = 5, beef02 = 5,
                        liver = 4, chix.no.sand = 2, chix.sk = 3, chix.no = 3, chix.dog = 1.5,
                        chix.liver = 1, egg.beat = 1, eggs.omega = 1, eggs = 1),
  seafood      = c(tuna = 3.5, fr.fish.kids = 2, shrimp.ckd = 3, dk.fish = 4, oth.fish = 4),
  plant        = c(nuts = 2, walnuts = 2, oth.nuts = 2, p.bu = 1, beans = 2, tofu = 2),
  # Refined grains from all sources, as in FPED: breads, cereals, grain dishes, the
  # bread in sandwiches and grain-based desserts. Cold cereal is counted as half
  # refined (brand-level whole-grain content is not available). Whole grains come
  # from Channing's whole-grain grams, so mixed items are not split further.
  refined_grain = c(wh.br = 1, rye.br = 1, eng.muff = 2, muff = 2, wh.rice = 2, pasta = 2,
                    tortillas = 2, pancak = 2, crax = 1, pizza = 3, pretzel = 1,
                    ckd.cer = 2, cold.cereal = 0.5,
                    chix.no.sand = 2, bologna = 2, sand.bf.ham = 1,
                    choc.chip.cookie = 0.5, coox.home.cc = 0.5, coox.nofat = 0.5, brownie = 0.5,
                    donut = 1.5, cake.home = 1.5, cake.comm = 1.5, pie.home = 1.5, pie.comm = 1.5,
                    s.roll.lf = 1.5, s.roll.c = 1.5, s.roll.h = 1.5)
)
weighted_srv <- function(df, w) {
  rowSums(sweep(as.matrix(df[, paste0("srv_", gsub(".", "_", names(w), fixed = TRUE)), drop = FALSE]),
                2, w, `*`))
}

# dietaryindex changed the HEI2015() input units in April 2024 (v1: sodium g, added
# sugar and saturated fat as % energy; v2: sodium mg, added sugar tsp, saturated
# fat g). Detect the installed convention with a known test case instead of
# assuming one, so results do not depend silently on the package version.
detect_hei2015_units <- function() {
  t <- data.frame(id = 1, kcal = 2000, x = 0)
  run <- function(sod, sug, sat) dietaryindex::HEI2015(
    SERV_DATA = t, RESPONDENTID = t$id, TOTALKCAL_HEI2015 = t$kcal, TOTALFRT_SERV_HEI2015 = t$x,
    FRT_SERV_HEI2015 = t$x, VEG_SERV_HEI2015 = t$x, GREENNBEAN_SERV_HEI2015 = t$x,
    TOTALPRO_SERV_HEI2015 = t$x, SEAPLANTPRO_SERV_HEI2015 = t$x, WHOLEGRAIN_SERV_HEI2015 = t$x,
    DAIRY_SERV_HEI2015 = t$x, FATTYACID_SERV_HEI2015 = t$x + 2.5, REFINEDGRAIN_SERV_HEI2015 = t$x,
    SODIUM_SERV_HEI2015 = sod, ADDEDSUGAR_SERV_HEI2015 = sug, SATFAT_SERV_HEI2015 = sat)
  # 2000 kcal with 2.0 g sodium (1.0 g/1000 kcal), 5% energy from added sugar and
  # 7% energy from saturated fat must each score 10 under the correct units
  max_score <- function(r) all(c(r$HEI2015_SODIUM, r$HEI2015_ADDEDSUGAR, r$HEI2015_SATFAT) > 9.999)
  if (max_score(run(2000, 2000 * 0.05 / 16, 2000 * 0.07 / 9))) return("v2")   # mg, tsp, g
  if (max_score(run(2.0, 5, 7))) return("v1")                                # g, %E, %E
  stop("Could not determine the input units of dietaryindex::HEI2015(); check the package version.")
}

calculate_HEI2015 <- function(df) {
  units <- detect_hei2015_units()
  whole_fruit <- weighted_srv(df, HEI_CUP_EQ$whole_fruit)
  juice       <- weighted_srv(df, HEI_CUP_EQ$juice)
  dark_green  <- weighted_srv(df, HEI_CUP_EQ$dark_green)
  legume_cup  <- weighted_srv(df, HEI_CUP_EQ$legumes)
  mpe         <- weighted_srv(df, HEI_OZ_EQ$meat_poultry_eggs)
  seafood     <- weighted_srv(df, HEI_OZ_EQ$seafood)
  plant_pro   <- weighted_srv(df, HEI_OZ_EQ$plant)
  inp <- data.frame(
    RESPONDENTID = df$record_id,
    TOTALKCAL    = df$calor,
    TOTALFRT     = whole_fruit + juice,
    FRT          = whole_fruit,
    VEG          = weighted_srv(df, HEI_CUP_EQ$veg_other) + dark_green + legume_cup,
    GREENNBEAN   = dark_green + legume_cup,
    TOTALPRO     = mpe + seafood + plant_pro,
    SEAPLANTPRO  = seafood + plant_pro,
    WHOLEGRAIN   = df$wholegrain_oz_eq,
    DAIRY        = weighted_srv(df, HEI_CUP_EQ$dairy),
    FATTYACID    = (df$poly + df$monfat) / df$satfat,
    REFINEDGRAIN = weighted_srv(df, HEI_OZ_EQ$refined_grain),
    SODIUM       = if (units == "v2") df$sodium else df$sodium / 1000,
    ADDEDSUGAR   = if (units == "v2") df$addsug / 4 else 100 * df$addsug * 4 / df$calor,
    SATFAT       = if (units == "v2") df$satfat else 100 * df$satfat * 9 / df$calor
  )
  res <- dietaryindex::HEI2015(
    SERV_DATA = inp, RESPONDENTID = inp$RESPONDENTID, TOTALKCAL_HEI2015 = inp$TOTALKCAL,
    TOTALFRT_SERV_HEI2015 = inp$TOTALFRT, FRT_SERV_HEI2015 = inp$FRT, VEG_SERV_HEI2015 = inp$VEG,
    GREENNBEAN_SERV_HEI2015 = inp$GREENNBEAN, TOTALPRO_SERV_HEI2015 = inp$TOTALPRO,
    SEAPLANTPRO_SERV_HEI2015 = inp$SEAPLANTPRO, WHOLEGRAIN_SERV_HEI2015 = inp$WHOLEGRAIN,
    DAIRY_SERV_HEI2015 = inp$DAIRY, FATTYACID_SERV_HEI2015 = inp$FATTYACID,
    REFINEDGRAIN_SERV_HEI2015 = inp$REFINEDGRAIN, SODIUM_SERV_HEI2015 = inp$SODIUM,
    ADDEDSUGAR_SERV_HEI2015 = inp$ADDEDSUGAR, SATFAT_SERV_HEI2015 = inp$SATFAT)
  res <- res %>% select(RESPONDENTID, HEI_2015 = HEI2015_ALL, HEI2015_TOTALFRT:HEI2015_SATFAT)
  df %>% left_join(res, by = c("record_id" = "RESPONDENTID"))
}

# ----------------------------------------------------------------------------------
# 6. aMED (Fung et al., Am J Clin Nutr 2005; Harvard FFQ food definitions)
# ----------------------------------------------------------------------------------
# One point for intake at or above the sex-specific cohort median (non-consumers
# score 0); red/processed meat scores 1 below the median. Fruit includes 100% juice;
# legumes = tofu, string beans, peas/lima beans, beans/lentils; alcohol 10-25 g/d
# (men) or 5-15 g/d (women).
calculate_aMED <- function(df) {
  df$.amed_fruit   <- df$fruit_servings + df$fruit_juice_servings
  df$.amed_legumes <- srv(df, c("tofu", "st.beans", "peas", "beans"))
  df$.amed_veg     <- srv(df, setdiff(FG_ITEMS$veg, c("st.beans", "peas")))
  df$.amed_mufasfa <- df$monfat / df$satfat
  healthy <- function(x, m) as.integer(x >= m & x > 0)
  df %>%
    group_by(sex) %>%
    mutate(
      amed_veg      = healthy(.amed_veg, median(.amed_veg)),
      amed_fruit    = healthy(.amed_fruit, median(.amed_fruit)),
      amed_nuts     = healthy(nut_servings, median(nut_servings)),
      amed_legumes  = healthy(.amed_legumes, median(.amed_legumes)),
      amed_wgrain   = healthy(whgrn, median(whgrn)),
      amed_fish     = healthy(fish_servings, median(fish_servings)),
      amed_mufa_sfa = healthy(.amed_mufasfa, median(.amed_mufasfa)),
      amed_redmeat  = as.integer(red_meat_servings < median(red_meat_servings) | red_meat_servings == 0)
    ) %>%
    ungroup() %>%
    mutate(
      amed_alcohol = as.integer((sex == 1 & alco >= 10 & alco <= 25) | (sex == 2 & alco >= 5 & alco <= 15)),
      aMED = amed_veg + amed_fruit + amed_nuts + amed_legumes + amed_wgrain + amed_fish +
        amed_mufa_sfa + amed_redmeat + amed_alcohol
    ) %>%
    select(-starts_with(".amed_"))
}

# ----------------------------------------------------------------------------------
# 7. PDI / hPDI / uPDI (Satija et al., PLoS Med 2016): 18 groups, quintile scores
# ----------------------------------------------------------------------------------
PDI_GROUPS <- list(
  healthy_plant = list(
    whole_grains = "WHOLEGRAIN_OZ",   # Channing whole-grain grams / 16
    fruits       = FG_ITEMS$whole_fruit,
    vegetables   = setdiff(FG_ITEMS$veg, c("st.beans", "peas")),
    nuts         = FG_ITEMS$nuts,
    legumes      = c("st.beans", "tofu", "beans", "peas"),
    veg_oils     = c("olive.oil", "o_and_v_oil"),      # olive oil; oil-based salad dressing
    tea_coffee   = c("tea", "coff", "decaf", "herb.tea")),
  less_healthy_plant = list(
    fruit_juices   = FG_ITEMS$juice,
    # cold cereal counted as half refined (brand-level whole-grain content not available)
    refined_grains = c(wh.br = 1, eng.muff = 1, muff = 1, wh.rice = 1, pancak = 1, crax = 1,
                       pasta = 1, tortillas = 1, cold.cereal = 0.5),
    potatoes       = c("ff.pot", "pot", "pot.chip"),
    ssb            = FG_ITEMS$ssb,
    sweets         = c("choc", "choc.dark", "candy_and_nuts", "candy", "choc.chip.cookie",
                       "coox.home.cc", "coox.nofat", "brownie", "donut", "cake.home",
                       "cake.comm", "pie.home", "pie.comm", "s.roll.lf", "s.roll.c",
                       "s.roll.h", "jam")),
  animal = list(
    animal_fat    = c("bu"),
    dairy         = c("skim.kids", "milk2", "milk", "cream", "yog.fr.nonfat", "ice.cr",
                      "yog", "yog.plain", "cot.ch", "cr.ch", "oth.ch"),
    eggs          = FG_ITEMS$eggs,
    fish_seafood  = FG_ITEMS$fish,
    meat          = c(FG_ITEMS$red_meat, FG_ITEMS$poultry),
    misc_animal   = c("pizza", "chow", "mayo", "mayo.d"))
)

# Quintile scores 1-5 (ties share a score). When quintile cut-points are not unique
# because >20% do not eat the food, non-consumers score 1 and consumers are split
# into quartiles scored 2-5.
score_quintiles <- function(x) {
  n <- sum(!is.na(x))
  br <- quantile(x, probs = seq(0, 1, 0.2), na.rm = TRUE, names = FALSE)
  if (!anyDuplicated(br)) return(as.integer(cut(x, br, include.lowest = TRUE, labels = FALSE)))
  if (mean(x == 0, na.rm = TRUE) > 0.2) {
    s <- ifelse(x == 0, 1L, NA_integer_)
    pos <- which(x > 0)
    r <- rank(x[pos], ties.method = "average")
    s[pos] <- 2L + pmin(3L, as.integer(floor(4 * (r - 0.5) / length(pos))))
    return(s)
  }
  r <- rank(x, ties.method = "average")
  1L + pmin(4L, as.integer(floor(5 * (r - 0.5) / n)))
}

calculate_PDI <- function(df) {
  grp_amount <- function(items) {
    if (identical(items, "WHOLEGRAIN_OZ")) df$wholegrain_oz_eq
    else if (is.numeric(items)) weighted_srv(df, items) else srv(df, items)
  }
  sc <- list()
  for (cls in names(PDI_GROUPS)) for (g in names(PDI_GROUPS[[cls]])) {
    df[[paste0("pdi_", g)]] <- grp_amount(PDI_GROUPS[[cls]][[g]])
    sc[[cls]][[g]] <- score_quintiles(df[[paste0("pdi_", g)]])
  }
  positive <- function(cls) Reduce(`+`, sc[[cls]])
  reverse  <- function(cls) Reduce(`+`, lapply(sc[[cls]], function(s) 6L - s))
  df$PDI  <- positive("healthy_plant") + positive("less_healthy_plant") + reverse("animal")
  df$hPDI <- positive("healthy_plant") + reverse("less_healthy_plant")  + reverse("animal")
  df$uPDI <- reverse("healthy_plant")  + positive("less_healthy_plant") + reverse("animal")
  df
}

# ----------------------------------------------------------------------------------
# 8. Animal protein (% of total protein from animal sources)
# ----------------------------------------------------------------------------------
calculate_animal_score <- function(df) {
  df %>% mutate(animal_score = 100 * aprot / prot)
}

# ----------------------------------------------------------------------------------
# 9. US Healthy Food Diversity index (US-HFD; Vadiveloo et al., Br J Nutr 2014),
#    built on Drescher et al. (J Nutr 2007): Berry index x health value
#        HFD = (1 - sum s_i^2) * sum(hf_i * s_i) / max(hf)
#    s_i  = share of food group i in the total VOLUME of the diet (cups/day).
#           Equivalents are converted to cups as in Vadiveloo: grains 1 oz-eq =
#           1/2 cup; meat, poultry, eggs and seafood 1 oz-eq = 1/4 cup; nuts, seeds
#           and soy 1 oz-eq = 1/8 cup; fats and added sugars 48 tsp = 1 cup (fat
#           45 kcal/tsp, sugar 4.2 g/tsp). Alcohol is excluded, as in Vadiveloo.
#    hf_i = the group's share of the recommended volume within its category x the
#           category weight: "emphasise" 78% (vegetables, fruit, whole grains,
#           dairy, seafood, nuts/seeds/soy, oils), "include" 20% (refined grains;
#           meat, poultry and eggs), "limit" 2% (solid fats and added sugars, split
#           equally). Recommended amounts: the 2,000-kcal USDA Food Pattern of the
#           2010 Dietary Guidelines, as in Vadiveloo. This reproduces the two health
#           factors the paper prints (whole grains 0.78 x 0.16 = 0.12; maximum 0.25).
#    FFQ adaptation: no MPED disaggregation, so sugared drinks and sweets enter
#    through Channing's added-sugar total (and desserts' flour through refined
#    grains); oils = olive oil, oil-based salad dressing and mayonnaise; solid fats
#    = butter, cream and cream cheese only.
# ----------------------------------------------------------------------------------
HFD_ITEMS_CUP <- list(   # cup-equivalents per FFQ serving (from the HEI-2015 tables)
  dark_green_veg = HEI_CUP_EQ$dark_green,
  red_orange_veg = HEI_CUP_EQ$veg_other[c("tom", "tom.j", "tom.s", "salsa", "carrot.r", "carrot.c",
                                          "yel.sqs", "swt.pot")],
  legumes        = HEI_CUP_EQ$legumes,
  starchy_veg    = HEI_CUP_EQ$veg_other[c("corn", "peas", "pot", "ff.pot")],
  other_veg      = HEI_CUP_EQ$veg_other[c("st.beans", "cabb.cole", "caul", "brusl", "mix.veg", "zuke",
                                          "ice.let", "celery", "peppers", "onions", "onions1", "avocado")],
  whole_fruit    = HEI_CUP_EQ$whole_fruit,
  fruit_juice    = HEI_CUP_EQ$juice,
  dairy          = HEI_CUP_EQ$dairy
)
HFD_TSP <- list(         # teaspoons of fat per FFQ serving (1 tsp = 5 g fat)
  oils       = c(olive.oil = 3, o_and_v_oil = 2.25, mayo = 2.4, mayo.d = 1),  # 1 tbs oil; 1-2 tbs
  # dressing ~half oil
  solid_fats = c(bu = 0.8, cream = 0.6, cr.ch = 2)                            # pat, 1 tbs, 1 oz
)
hfd_health_factors <- function() {
  veg  <- c(dark_green_veg = 1.5, red_orange_veg = 5.5, legumes = 1.5, starchy_veg = 5, other_veg = 4) / 7
  emph <- c(veg, whole_fruit = 1, fruit_juice = 1,        # 2 cups fruit, at least half whole
            whole_grains = 3 * 0.5, dairy = 3,             # 3 oz-eq whole grains = 1.5 cups
            seafood = 8 / 7 * 0.25, nuts_seeds_soy = 4 / 7 * 0.125,
            oils = 27 * 9 / 45 / 48)                       # 27 g/day
  incl <- c(refined_grains = 3 * 0.5, meat_poultry_eggs = 24 / 7 * 0.25)
  c(0.78 * emph / sum(emph), 0.20 * incl / sum(incl), solid_fats = 0.01, added_sugars = 0.01)
}
hfd_volumes <- function(df) {   # cups/day by food group
  cup <- lapply(HFD_ITEMS_CUP, function(w) weighted_srv(df, w))
  tsp <- lapply(HFD_TSP, function(w) weighted_srv(df, w))
  cbind(as.data.frame(cup),
        whole_grains      = df$wholegrain_oz_eq * 0.5,
        refined_grains    = weighted_srv(df, HEI_OZ_EQ$refined_grain) * 0.5,
        seafood           = weighted_srv(df, HEI_OZ_EQ$seafood) * 0.25,
        meat_poultry_eggs = weighted_srv(df, HEI_OZ_EQ$meat_poultry_eggs) * 0.25,
        nuts_seeds_soy    = weighted_srv(df, HEI_OZ_EQ$plant[c("nuts", "walnuts", "oth.nuts", "p.bu", "tofu")]) * 0.125,
        oils              = tsp$oils / 48,
        solid_fats        = tsp$solid_fats / 48,
        added_sugars      = df$addsug / 4.2 / 48)
}
calculate_HFD <- function(df) {
  hf  <- hfd_health_factors()
  vol <- as.matrix(hfd_volumes(df)[, names(hf)])
  share <- vol / rowSums(vol)
  df$HFD <- (1 - rowSums(share^2)) * as.vector(share %*% hf) / max(hf)
  df
}

calculate_all_diet_indices <- function(df) {
  # Remove Hmisc 'labelled' classes, which break dplyr::case_when() inside dietaryindex
  df <- df %>% mutate(across(where(is.numeric), ~ as.numeric(.x)))
  df <- calculate_food_groups(df)
  df <- calculate_AHEI(df)
  df <- calculate_HEI2015(df)
  df <- calculate_aMED(df)
  df <- calculate_PDI(df)
  df <- calculate_animal_score(df)
  df <- calculate_HFD(df)
  idx <- c("AHEI", "HEI_2015", "aMED", "PDI", "hPDI", "uPDI", "animal_score", "HFD")
  if (any(is.na(df[, idx]))) warning("Missing values in: ",
                                     paste(idx[colSums(is.na(df[, idx])) > 0], collapse = ", "))
  df
}

ffq_with_indices <- calculate_all_diet_indices(AllMetdataFiber)

# 2. Define index labels (display names for the table)
index_labels <- c(
  AHEI         = "Alternative Healthy Eating Index-2010 (AHEI-2010)",
  HEI_2015     = "Healthy Eating Index-2015 (HEI-2015)",
  aMED         = "Alternate Mediterranean Diet Score (aMED)",
  PDI          = "Plant-based Diet Index (PDI)",
  hPDI         = "Healthful Plant-based Diet Index (hPDI)",
  uPDI         = "Unhealthful Plant-based Diet Index (uPDI)",
  animal_score = "Animal score (% of protein from animal foods)",
  HFD          = "Healthy Food Diversity index (HFD)"
)

# 3. Multivariable formula (shared across all indices)
mv_formula <- Surv(pfs_mo, pod_status) ~ index_z + ageby10 + ecog_1to5_final +
  cancer_RCCvsUC_NAME + stage.simplified.factor

# 4. Fit univariable and multivariable Cox models for each index
#    Each index is standardised to mean 0, SD 1 so HRs are per 1-SD higher score
tableS3_fits <- lapply(names(index_labels), function(idx) {
  d <- ffq_with_indices
  d$index_z <- as.numeric(scale(d[[idx]]))
  list(
    uv = summary(coxph(Surv(pfs_mo, pod_status) ~ index_z, data = d)),
    mv = summary(coxph(mv_formula, data = d))
  )
})
names(tableS3_fits) <- names(index_labels)

# 5. Bundle everything needed by the notebook into one object
tableS3_data <- list(
  ffq_with_indices = ffq_with_indices,
  index_labels     = index_labels,
  fits             = tableS3_fits
)

saveRDS(tableS3_data, "data/gu_survey_cohort_dietary_indices.RDS")

