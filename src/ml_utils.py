from __future__ import annotations

from pathlib import Path
import json
import pickle
import numpy as np
import pandas as pd

from sklearn.model_selection import train_test_split
from sklearn.metrics import r2_score, mean_absolute_error, mean_squared_error
from sklearn.ensemble import RandomForestRegressor


def train_regression_model(
    X: pd.DataFrame,
    y: pd.Series,
    random_state: int = 42,
) -> tuple[RandomForestRegressor, dict]:
    """
    Trains a RandomForest regressor (solid baseline) and returns model + metrics.
    """
    X_train, X_test, y_train, y_test = train_test_split(
        X,y, test_size=0.2, random_state=random_state
    )

    model = RandomForestRegressor(
        n_estimators=400,
        random_state=random_state,
        n_jobs=-1,
    )
    model.fit(X_train, y_train)

    pred = model.predict(X_test)

    metrics = {
        "n_samples": int(len(X)),
        "n_features": int(X.shape[1]),
        "test_size": 0.2,
        "random_state": random_state,
        "r2": float(r2_score(y_test, pred)),
        "mae": float(mean_absolute_error(y_test, pred)),
        "rmse": float(np.sqrt(mean_squared_error(y_test, pred))),
        "y_test_mean": float(np.mean(y_test)),
        "y_test_std": float(np.std(y_test)),
    }

    return model, metrics

def save_pickle(obj, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as f:
        pickle.dump(obj, f)
    return path

def save_json(d: dict, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(d, indent=2))
    return path