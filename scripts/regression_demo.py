"""Statistical design check on synthetic numeric fixtures. No biological inputs."""
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import make_scorer
from sklearn.model_selection import GridSearchCV, KFold, train_test_split
from sklearn.neighbors import KNeighborsRegressor
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVR


def rank_corr(y, pred):
    value = spearmanr(y,pred).statistic
    if not np.isfinite(value):
        raise ValueError("Undefined rank correlation")
    return value


def models(seed):
    return {
        "kNN": (KNeighborsRegressor(), {"model__n_neighbors":[3,7]}),
        "SVR": (SVR(), {"model__C":[1.,10.]}),
        "RF": (RandomForestRegressor(random_state=seed,n_estimators=32),
               {"model__min_samples_leaf":[1,3]})
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repeats",type=int,choices=[2,50],default=2)
    parser.add_argument("--root",type=Path,default=Path("outputs/extended"))
    args = parser.parse_args()
    out = args.root/"synthetic"/str(args.repeats)
    out.mkdir(parents=True,exist_ok=True)
    seed = json.loads(Path("configs/extended.json").read_text())["seed"]
    metadata = out/"source.txt"
    identity = str(seed)+"\n"+Path(__file__).read_text()
    if metadata.exists() and metadata.read_text()!=identity:
        raise ValueError("Fixture settings changed, choose a fresh --root")
    metadata.write_text(identity)
    rng = np.random.default_rng(seed)
    x = rng.normal(size=(100,1280))
    extra = rng.normal(size=(len(x),4))
    y = x[:,0] + extra[:,0] + rng.normal(size=len(x))
    designs = {"base": x,"plus_A": np.c_[x,extra[:,:2]],"plus_B":np.c_[x,extra[:,2:]]}
    np.savez(out/"fixture.npz",**designs,response=y)
    all_results = []
    for r in range(args.repeats):
        state = seed + r
        checkpoint = out/f"predictions_{state}.csv"
        if checkpoint.exists():
            all_results.append(pd.read_csv(checkpoint))
            continue
        train,test = train_test_split(np.arange(len(y)),test_size=.2,random_state=state)
        np.savez(out/f"split_{state}.npz",train=train,test=test)
        cv = list(KFold(3,shuffle=True,random_state=state).split(train))
        rows = []
        for name,features in designs.items():
            for label,(model,grid) in models(state).items():
                pipe = Pipeline([("scale",StandardScaler()),("model",model)])
                search = GridSearchCV(pipe,grid,scoring=make_scorer(rank_corr),cv=cv,error_score="raise")
                start = perf_counter()
                search.fit(features[train],y[train])
                pred = search.predict(features[test])
                rows.append(pd.DataFrame(dict(seed=state,design=name,model=label,
                            dimensions=features.shape[1],index=test,observed=y[test],prediction=pred,
                            spearman=rank_corr(y[test],pred),params=json.dumps(search.best_params_),
                            seconds=perf_counter()-start)))
        tmp = checkpoint.with_suffix(".tmp")
        pd.concat(rows).to_csv(tmp,index=False)
        tmp.replace(checkpoint)
        all_results.append(pd.read_csv(checkpoint))
    predictions = pd.concat(all_results)
    predictions.to_csv(out/"predictions.csv",index=False)
    results = predictions.drop(columns=["index","observed","prediction"]).drop_duplicates()
    if len(results)!=args.repeats*9:
        raise ValueError("Incomplete paired comparisons")
    results.to_csv(out/"per_replication.csv",index=False)
    results.groupby(["design","model"]).spearman.agg(["mean","std"]).to_csv(out/"summary.csv")


if __name__=="__main__":
    main()
