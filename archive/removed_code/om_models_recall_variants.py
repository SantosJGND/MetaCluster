# Removed from metagenomics_utils/overlap_manager/om_models.py (original lines 339-449).
# Recall variants morf_optimized / moxgb_optimized / monn_optimized: not used by the manuscript or ml_api.

def moxgb_bayes_optimized(X_train, Y_train):
    import optuna
    from sklearn.model_selection import KFold, cross_val_score
    from sklearn.multioutput import MultiOutputRegressor
    from xgboost import XGBRegressor

    cv = KFold(n_splits=10, shuffle=True, random_state=42)

    def objective_rf(trial):

        n_estimators = trial.suggest_int("n_estimators", 50, 300)
        max_depth = trial.suggest_int("max_depth", 3, 20)
        learning_rate = trial.suggest_float("learning_rate", 0.01, 0.3)
        reg_alpha = trial.suggest_float("reg_alpha", 0.0, 1.0)
        reg_lambda = trial.suggest_float("reg_lambda", 0.0, 1.0)

        model = MultiOutputRegressor(
            XGBRegressor(
                learning_rate=learning_rate,
                reg_alpha=reg_alpha,
                reg_lambda=reg_lambda,
                n_estimators=n_estimators,
                max_depth=max_depth,
                random_state=42,
            )
        )

        scores = cross_val_score(model, X_train, Y_train, cv=cv, scoring="neg_mean_absolute_error").mean()
        return scores

    study_rf = optuna.create_study(direction="minimize")
    study_rf.optimize(objective_rf, n_trials=50)
    rf_optuna = MultiOutputRegressor(XGBRegressor(**study_rf.best_params))
    rf_optuna.fit(X_train, Y_train)

    return rf_optuna, study_rf


def random_forest_reg_multioutput_bayes_optimized(X_train, Y_train):
    import optuna
    from sklearn.ensemble import RandomForestRegressor
    from sklearn.model_selection import KFold, cross_val_score
    from sklearn.multioutput import MultiOutputRegressor

    cv = KFold(n_splits=10, shuffle=True, random_state=42)

    def objective_rf(trial):
        n_estimators = trial.suggest_int("n_estimators", 50, 300)
        max_depth = trial.suggest_int("max_depth", 3, 20)
        min_samples_split = trial.suggest_int("min_samples_split", 2, 20)
        min_samples_leaf = trial.suggest_int("min_samples_leaf", 1, 20)

        model = MultiOutputRegressor(
            RandomForestRegressor(
                n_estimators=n_estimators,
                max_depth=max_depth,
                min_samples_split=min_samples_split,
                min_samples_leaf=min_samples_leaf,
                random_state=42,
            )
        )

        scores = cross_val_score(model, X_train, Y_train, cv=cv, scoring="neg_mean_absolute_error").mean()
        return scores

    study_rf = optuna.create_study(direction="minimize")
    study_rf.optimize(objective_rf, n_trials=50)
    rf_optuna = MultiOutputRegressor(RandomForestRegressor(**study_rf.best_params))
    rf_optuna.fit(X_train, Y_train)

    best_params = study_rf.best_params
    best_model = MultiOutputRegressor(RandomForestRegressor(**best_params))
    best_model.fit(X_train, Y_train)
    return best_model, study_rf


def neural_network_multioutput_bayes_optimized(X_train, Y_train):
    import optuna
    from sklearn.model_selection import KFold, cross_val_score
    from sklearn.multioutput import MultiOutputRegressor
    from sklearn.neural_network import MLPRegressor

    cv = KFold(n_splits=10, shuffle=True, random_state=42)

    def objective_nn(trial):
        hidden_layer_sizes = trial.suggest_categorical(
            "hidden_layer_sizes", [(20, 50, 30), (20, 50, 50), (100, 50, 50), (40, 60, 20)]
        )
        activation = trial.suggest_categorical("activation", ["relu", "tanh"])
        alpha = trial.suggest_float("alpha", 1e-5, 1e-2, log=True)

        model = MultiOutputRegressor(
            MLPRegressor(
                hidden_layer_sizes=hidden_layer_sizes, activation=activation, alpha=alpha, max_iter=500, random_state=42
            )
        )

        scores = cross_val_score(model, X_train, Y_train, cv=cv, scoring="neg_mean_absolute_error").mean()
        return scores

    study_nn = optuna.create_study(direction="minimize")
    study_nn.optimize(objective_nn, n_trials=50)
    nn_optuna = MultiOutputRegressor(MLPRegressor(**study_nn.best_params))
    nn_optuna.fit(X_train, Y_train)

    best_params = study_nn.best_params
    best_model = MultiOutputRegressor(MLPRegressor(**best_params))
    best_model.fit(X_train, Y_train)
    return best_model, study_nn


