test_that("dimension reduction prefers CPUs per task over the task count", {
  withr::local_envvar(c(SLURM_CPUS_PER_TASK = "8", SLURM_NTASKS = "1"))
  expect_identical(.dimred_threads(), 8L)
})

test_that("dimension reduction uses the task count only on a single node", {
  withr::local_envvar(c(
    SLURM_CPUS_PER_TASK = NA_character_,
    SLURM_NTASKS = "4",
    SLURM_JOB_NUM_NODES = "1"
  ))
  expect_identical(.dimred_threads(), 4L)
  Sys.setenv(SLURM_JOB_NUM_NODES = "2")
  expect_identical(.dimred_threads(), 1L)
  Sys.unsetenv(c("SLURM_NTASKS", "SLURM_JOB_NUM_NODES"))
  expect_identical(.dimred_threads(), 1L)
})

test_that("dimension reduction reports an invalid allocation", {
  withr::local_envvar(c(SLURM_CPUS_PER_TASK = "1.5"))
  expect_error(.dimred_threads(), "SLURM_CPUS_PER_TASK must be a positive integer")
})
