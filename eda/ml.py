"""D19: bounded scientific ML. Synthetic fixtures only; grouped design holdout, no qualification."""
from typing import Any as _EDAAny
import numpy as np
from sklearn.linear_model import LinearRegression,Ridge,Lasso,ElasticNet
from sklearn.ensemble import RandomForestRegressor,GradientBoostingRegressor,IsolationForest
from sklearn.svm import SVR
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import mean_absolute_error,r2_score
from .spec import model,result,require,positive,nonnegative
def regression(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny',estimator: '_EDAAny') -> 'dict[str, _EDAAny]':
    X=np.asarray(x,dtype=float);Y=np.asarray(y,dtype=float);G=np.asarray(groups)
    require(X.ndim==2 and Y.ndim==G.ndim==1 and len(X)==len(Y)==len(G) and 4<=len(X)<=5000 and 1<=X.shape[1]<=100,"Training shape/budget")
    tr=G!=heldout;te=~tr;require(tr.sum()>=3 and te.sum()>=2 and len(set(G[tr]))>=2,"Two training groups and held-out group required")
    P=np.asarray(predict,dtype=float);require(P.ndim==2 and 1<=len(P)<=5000 and P.shape[1]==X.shape[1],"Prediction feature mismatch")
    estimator.fit(X[tr],Y[tr]);test=estimator.predict(X[te]);p=estimator.predict(P)
    return result({"first_prediction":p[0],"heldout_mae":mean_absolute_error(Y[te],test),"heldout_r2":r2_score(Y[te],test,force_finite=True),"train_count":int(tr.sum()),"test_count":int(te.sum())},series={"actual":Y[te],"predicted":test},predictions=p,provenance={"training_groups":sorted(set(G[tr])),"heldout_group":heldout,"validation":"group holdout; synthetic fixture, not representative process data"})
REG=dict(x=[[0.],[1.],[2.],[3.],[4.],[5.]],y=[1.,3.,5.,7.,9.,11.],groups=["a","a","b","b","c","c"],heldout="c",predict=[[6.]])
@model("D19-F01","Linear regression surrogate","Ordinary least squares; grouped holdout","arbitrary",REG,dict(first_prediction=13.,heldout_mae=0.))
def linear(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny') -> '_EDAAny':return regression(x,y,groups,heldout,predict,LinearRegression())
@model("D19-F02","Ridge surrogate","L2 regression on supplied design matrix; grouped holdout","arbitrary",dict(**REG,alpha=1.),dict(first_prediction=11.5))
def ridge(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny',alpha: 'float') -> 'dict[str, _EDAAny]':
    positive(alpha=alpha);return regression(x,y,groups,heldout,predict,Ridge(alpha=alpha))
@model("D19-F03","Lasso feature selection","L1 sparse regression on supplied design matrix; grouped holdout","arbitrary",dict(**REG,alpha=.5),dict(first_prediction=11.2))
def lasso(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny',alpha: 'float') -> 'dict[str, _EDAAny]':
    positive(alpha=alpha);return regression(x,y,groups,heldout,predict,Lasso(alpha=alpha,max_iter=10000,tol=1e-10))
@model("D19-F04","Elastic net regression","Mixed L1/L2 regression; grouped holdout","arbitrary",dict(**REG,alpha=.5,l1_ratio=.5),dict(first_prediction=10.75))
def elastic(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny',alpha: 'float',l1_ratio: 'float') -> 'dict[str, _EDAAny]':
    positive(alpha=alpha);require(0<l1_ratio<=1,"l1_ratio must be positive and <=1")
    return regression(x,y,groups,heldout,predict,ElasticNet(alpha=alpha,l1_ratio=l1_ratio,max_iter=10000,tol=1e-10))
# Constant, independently known target is a sanity fixture for nonlinear regressors; not accuracy evidence.
CONST={**REG,"y":[3.,3.,3.,3.,3.,3.]}
@model("D19-F06","Random forest regression","Seeded bagged trees; grouped holdout, constant-target sanity check","arbitrary",dict(**CONST,trees=30,seed=7),dict(first_prediction=3.,heldout_mae=0.))
def forest(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny',trees: 'int',seed: 'int') -> 'dict[str, _EDAAny]':
    require(1<=trees<=200 and 0<=seed<=2**32-1,"Tree/seed limit");return regression(x,y,groups,heldout,predict,RandomForestRegressor(n_estimators=trees,random_state=seed,n_jobs=1,max_depth=12))
@model("D19-F07","Gradient boosted trees","Seeded gradient boosting; grouped holdout","arbitrary",dict(**CONST,trees=30,seed=7),dict(first_prediction=3.,heldout_mae=0.))
def boost(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny',trees: 'int',seed: 'int') -> 'dict[str, _EDAAny]':
    require(1<=trees<=200 and 0<=seed<=2**32-1,"Tree/seed limit");return regression(x,y,groups,heldout,predict,GradientBoostingRegressor(n_estimators=trees,random_state=seed,max_depth=3))
@model("D19-F09","Support vector regression","Scaled features and RBF SVR with grouped holdout","arbitrary",dict(**CONST,c=1.,epsilon=.1),dict(first_prediction=3.))
def svr(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny',c: 'float',epsilon: 'float') -> 'dict[str, _EDAAny]':
    positive(c=c);nonnegative(epsilon=epsilon);return regression(x,y,groups,heldout,predict,make_pipeline(StandardScaler(),SVR(C=c,epsilon=epsilon)))
@model("D19-F15","Principal component analysis","SVD orthogonal components; exploratory fit only","dimensionless",dict(x=[[0.,0.],[1.,1.],[2.,2.],[3.,3.]],components=1),dict(explained_fraction=1.))
def pca(x: 'list[_EDAAny]',components: 'int') -> 'dict[str, _EDAAny]':
    X=np.asarray(x,dtype=float);require(X.ndim==2 and 2<=len(X)<=5000 and 1<=components<=min(X.shape) and X.shape[1]<=100 and np.var(X)>0,"Invalid PCA shape")
    m=PCA(n_components=components).fit(X);return result({"explained_fraction":float(m.explained_variance_ratio_.sum())},transformed=m.transform(X),components=m.components_)
@model("D19-F16","Isolation Forest anomaly","Seeded anomaly ranking, supplied contamination; no operational fraud/safety claim","dimensionless",dict(x=[[0.],[.01],[.02],[.03],[100.]],contamination=.2,seed=42),dict(anomalies=1))
def isolation(x: 'list[_EDAAny]',contamination: 'float',seed: 'int') -> 'dict[str, _EDAAny]':
    X=np.asarray(x,dtype=float);require(X.ndim==2 and 5<=len(X)<=5000 and X.shape[1]<=100 and 0<contamination<=.5 and 0<=seed<=2**32-1,"Anomaly input limit")
    m=IsolationForest(n_estimators=100,contamination=contamination,random_state=seed,n_jobs=1).fit(X);p=m.predict(X)
    return result({"anomalies":int((p==-1).sum())},labels=p,scores=m.decision_function(X))
@model("D19-F17","K-means design clustering","Seeded k-means, exploratory fit","arbitrary",dict(x=[[0.],[0.],[10.],[10.]],clusters=2,seed=42),dict(inertia=0.))
def kmeans(x: 'list[_EDAAny]',clusters: 'int',seed: 'int') -> 'dict[str, _EDAAny]':
    X=np.asarray(x,dtype=float);require(X.ndim==2 and 2<=len(X)<=5000 and X.shape[1]<=100 and 1<=clusters<=min(len(X),50) and 0<=seed<=2**32-1,"Cluster bounds")
    m=KMeans(n_clusters=clusters,random_state=seed,n_init=10).fit(X);return result({"inertia":m.inertia_},labels=m.labels_,centers=m.cluster_centers_)
