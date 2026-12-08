# Removed from metagenomics_utils/overlap_manager/om_models.py (original lines 817-989).
# CutoffRecallModeller (recall model_interface 'direct'): legacy, superseded by direct_xgb.

class CutoffRecallModeller(RecallModeller):
    """
    Predict minimum bins k_min needed to achieve target_recall.

    Trains a RandomForest classifier: features -> k_min (1..data_set_divide).
    Supports predict_proba for probability-guided cutoff decisions.
    """

    model_save_filename = "cutoff_recall_bundle.pkl"

    def __init__(
        self,
        data_set_divide: int = 5,
        target_recall: float = 1.0,
        tax_level: str = "order",
        feature_transformer=None,
        sort_strategy: str = "reads",
        description: str | None = None,
    ):
        super().__init__(
            data_set_divide=data_set_divide,
            tax_level=tax_level,
            feature_transformer=feature_transformer,
            sort_strategy=sort_strategy,
            description=description or "Cutoff recall model (RandomForest)",
        )
        self.target_recall = target_recall
        self.model: RandomForestClassifier | None = None

    def _compute_k_min(self, row):
        for k in range(1, self.data_set_divide + 1):
            if row.get(f"index_recall_{k}", 0.0) >= self.target_recall:
                return k
        return self.data_set_divide

    def fit(
        self,
        m_stats_matrices,
        taxids_to_use,
        test_size=0.2,
        random_state=42,
    ):
        self.transformer.fit(m_stats_matrices, taxids_to_use=taxids_to_use)
        rows = [self.transformer.transform(m) for m in m_stats_matrices]
        full = pd.concat(rows, ignore_index=True)

        feat_cols = self.transformer.get_feature_names_out()
        target_cols = self.transformer.target_columns_

        X = full[feat_cols]
        recall_cols = [c for c in target_cols if c.startswith("index_recall_")]
        y = full[recall_cols].apply(self._compute_k_min, axis=1)

        logger = logging.getLogger(__name__)
        logger.info(
            "CutoffRecallModeller.fit: %d samples, %d features",
            len(full),
            len(feat_cols),
        )

        X_train, X_test, y_train, y_test = train_test_split(
            X,
            y,
            test_size=test_size,
            random_state=random_state,
        )
        self.X_test = X_test
        self.y_test = y_test

        clf = RandomForestClassifier(
            n_estimators=300,
            max_depth=12,
            min_samples_leaf=3,
            class_weight="balanced",
            random_state=42,
            n_jobs=-1,
        )
        clf.fit(X_train, y_train)
        self.model = clf
        self.RecP_feature_cols = feat_cols
        self.RecP_target_cols = target_cols
        self.date_trained = datetime.now(timezone.utc).isoformat()
        return self

    def predict_cutoff(self, X, target_recall=None, confidence=None):
        X_feat = self.transformer.transform(X)
        X_feat = X_feat[self.transformer.get_feature_names_out()]
        X_arr = X_feat.values

        if target_recall is not None and abs(target_recall - self.target_recall) > 1e-6:
            raise ValueError(
                f"CutoffRecallModeller trained for target_recall={self.target_recall}, "
                f"but predict_cutoff called with target_recall={target_recall}. "
                "Train a separate model per target recall or use --target_recall "
                f"matching the training value ({self.target_recall})."
            )
        if confidence is not None:
            proba = self.model.predict_proba(X_arr)[0]
            classes = list(self.model.classes_)
            full = np.zeros(self.data_set_divide)
            for c, p in zip(classes, proba):
                full[int(c) - 1] = p
            cum = np.cumsum(full)
            k = np.argmax(cum >= confidence) + 1 if np.any(cum >= confidence) else self.data_set_divide
        else:
            k = int(self.model.predict(X_arr)[0])
        return k / self.data_set_divide

    def save_model(self, output_directory: str):
        if self.model is None:
            print("No model to save.")
            return
        bundle = {
            "model_type": "rf_cutoff",
            "model_category": self.model_category,
            "description": self.description,
            "date_trained": self.date_trained,
            "model": self.model,
            "feature_names": self.RecP_feature_cols,
            "target_names": self.RecP_target_cols,
            "target_recall": self.target_recall,
            "data_set_divide": self.data_set_divide,
            "tax_level": self.tax_level,
            "transformer": self.transformer,
        }
        joblib.dump(bundle, os.path.join(output_directory, self.model_save_filename))

    def load_model(self, input_directory: str):
        try:
            bundle = joblib.load(os.path.join(input_directory, self.model_save_filename))
            if isinstance(bundle, dict):
                self.model = bundle.get("model")
                self.RecP_feature_cols = bundle.get("feature_names")
                self.RecP_target_cols = bundle.get("target_names")
                self.target_recall = bundle.get("target_recall", self.target_recall)
                self.data_set_divide = bundle.get("data_set_divide", self.data_set_divide)
                self.tax_level = bundle.get("tax_level", self.tax_level)
                self.description = bundle.get("description", self.description)
                self.date_trained = bundle.get("date_trained", self.date_trained)
                self.transformer = bundle.get("transformer")
            else:
                self.model = bundle
        except Exception as e:
            print(f"Error loading model: {e}")

    def evaluate_model(self, model, X_test, Y_test, output_filepath):
        from sklearn.metrics import accuracy_score

        Y_pred = model.predict(X_test)
        acc = accuracy_score(Y_test, Y_pred)
        with open(output_filepath, "w") as f:
            f.write(f"accuracy\t{acc}\n")
        return {"accuracy": acc}, {}

    def model_summary(self, model, X_test, Y_test, analysis_output_filedir):
        from sklearn.metrics import accuracy_score

        Y_pred = model.predict(X_test)
        acc = accuracy_score(Y_test, Y_pred)
        print(f"CutoffRecallModeller test accuracy = {acc:.3f}")
        output_filepath = os.path.join(analysis_output_filedir, "recall_model_analysis_results.txt")
        self.evaluate_model(model, X_test, Y_test, output_filepath)
        return {"accuracy": acc}, {}

    def feature_importance_dataframe(self):
        model = self.model
        if model is None or not hasattr(model, "feature_importances_"):
            return None
        if not self.RecP_feature_cols:
            return None
        return pd.Series(model.feature_importances_, index=self.RecP_feature_cols).sort_values(ascending=False)


