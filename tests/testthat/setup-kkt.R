# Every act_fit() a test makes is checked by the independent KKT oracle of
# helper-kkt.R (design §9, #91), for the whole run.
testthat::local_mocked_bindings(act_fit = checked_act_fit, .package = "zuactglm",
                                .env = testthat::teardown_env())
