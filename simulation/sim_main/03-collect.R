options(box.path = "R")

box::use(
  data.table[...],
  fs,
  bt = batchtools
)

reg = bt$loadRegistry(fs$path_home("scratch", "sim_borrow_long", "sim_main", "registry"))

res = rbindlist(bt$reduceResultsList())

res_dir = fs$path("simulation", "sim_main", "results")
if (!fs$dir_exists(res_dir)) fs$dir_create(res_dir)
saveRDS(res, fs$path(res_dir, paste0("simres_main_", Sys.Date()), ext = "rds"))
