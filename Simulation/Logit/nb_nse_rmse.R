

for(k in 1:length(nseq)){
  
  uni_rmse = sqrt(mean(rowSums((Res_uni[k,,]-rep(1,simulation)%*%t(theta0))^2)))
  uni_nb = sqrt(sum((colMeans(Res_uni[k,,])-theta0)^2))
  uni_nse = sqrt(mean(rowSums((Res_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_uni[k,,])))^2)))
  
  sopt_rmse = sqrt(mean(rowSums((Res_sopt[k,,]-rep(1,simulation)%*%t(theta0))^2)))
  sopt_nb = sqrt(sum((colMeans(Res_sopt[k,,])-theta0)^2))
  sopt_nse = sqrt(mean(rowSums((Res_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_sopt[k,,])))^2)))
  
  mMAS_opth_uni_rmse = sqrt(mean(rowSums((Res_mMAS_opth_uni[k,,]-rep(1,simulation)%*%t(theta0))^2)))
  mMAS_opth_uni_nb = sqrt(sum((colMeans(Res_mMAS_opth_uni[k,,])-theta0)^2))
  mMAS_opth_uni_nse = sqrt(mean(rowSums((Res_mMAS_opth_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_opth_uni[k,,])))^2)))
  mMAS_xy_uni_rmse = sqrt(mean(rowSums((Res_mMAS_xy_uni[k,,]-rep(1,simulation)%*%t(theta0))^2)))
  mMAS_xy_uni_nb = sqrt(sum((colMeans(Res_mMAS_xy_uni[k,,])-theta0)^2))
  mMAS_xy_uni_nse = sqrt(mean(rowSums((Res_mMAS_xy_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_xy_uni[k,,])))^2)))
  mMAS_opth_sopt_rmse = sqrt(mean(rowSums((Res_mMAS_opth_sopt[k,,]-rep(1,simulation)%*%t(theta0))^2)))
  mMAS_opth_sopt_nb = sqrt(sum((colMeans(Res_mMAS_opth_sopt[k,,])-theta0)^2))
  mMAS_opth_sopt_nse = sqrt(mean(rowSums((Res_mMAS_opth_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_opth_sopt[k,,])))^2)))
  mMAS_xy_sopt_rmse = sqrt(mean(rowSums((Res_mMAS_xy_sopt[k,,]-rep(1,simulation)%*%t(theta0))^2)))
  mMAS_xy_sopt_nb = sqrt(sum((colMeans(Res_mMAS_xy_uni[k,,])-theta0)^2))
  mMAS_xy_sopt_nse = sqrt(mean(rowSums((Res_mMAS_xy_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_xy_sopt[k,,])))^2)))
  
  rMAS_opth_uni_rmse = sqrt(mean(rowSums((Res_rMAS_opth_uni[k,,]-rep(1,simulation)%*%t(theta0))^2)))
  rMAS_opth_uni_nb = sqrt(sum((colMeans(Res_rMAS_opth_uni[k,,])-theta0)^2))
  rMAS_opth_uni_nse = sqrt(mean(rowSums((Res_rMAS_opth_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_opth_uni[k,,])))^2)))
  rMAS_xy_uni_rmse = sqrt(mean(rowSums((Res_rMAS_xy_uni[k,,]-rep(1,simulation)%*%t(theta0))^2)))
  rMAS_xy_uni_nb = sqrt(sum((colMeans(Res_rMAS_xy_uni[k,,])-theta0)^2))
  rMAS_xy_uni_nse = sqrt(mean(rowSums((Res_rMAS_xy_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_xy_uni[k,,])))^2)))
  rMAS_opth_sopt_rmse = sqrt(mean(rowSums((Res_rMAS_opth_sopt[k,,]-rep(1,simulation)%*%t(theta0))^2)))
  rMAS_opth_sopt_nb = sqrt(sum((colMeans(Res_rMAS_opth_sopt[k,,])-theta0)^2))
  rMAS_opth_sopt_nse = sqrt(mean(rowSums((Res_rMAS_opth_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_opth_sopt[k,,])))^2)))
  rMAS_xy_sopt_rmse = sqrt(mean(rowSums((Res_rMAS_xy_sopt[k,,]-rep(1,simulation)%*%t(theta0))^2)))
  rMAS_xy_sopt_nb = sqrt(sum((colMeans(Res_rMAS_xy_uni[k,,])-theta0)^2))
  rMAS_xy_sopt_nse = sqrt(mean(rowSums((Res_rMAS_xy_sopt[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_xy_sopt[k,,])))^2)))
  
  ds_rmse = sqrt(mean(rowSums((Res_ds[k,,]-rep(1,simulation)%*%t(theta0))^2)))
  ds_nb = sqrt(sum((colMeans(Res_ds[k,,])-theta0)^2))
  ds_nse = sqrt(mean(rowSums((Res_ds[k,,]-rep(1,simulation)%*%t(colMeans(Res_ds[k,,])))^2)))
  
  cs_rmse = sqrt(mean(rowSums((Res_cs[k,,]-rep(1,simulation)%*%t(theta0))^2)))
  cs_nb = sqrt(sum((colMeans(Res_cs[k,,])-theta0)^2))
  cs_nse = sqrt(mean(rowSums((Res_cs[k,,]-rep(1,simulation)%*%t(colMeans(Res_cs[k,,])))^2)))
  
  
  tuni = mean(Res_tuni[k,])
  tmMAS_opth_uni = mean(Res_tmMAS_opth_uni[k,])
  tmMAS_xy_uni = mean(Res_tmMAS_xy_uni[k,])
  tmMAS_opth_sopt = mean(Res_tmMAS_opth_sopt[k,])
  tmMAS_xy_sopt = mean(Res_tmMAS_xy_sopt[k,])
  trMAS_opth_uni = mean(Res_trMAS_opth_uni[k,])
  trMAS_xy_uni = mean(Res_trMAS_xy_uni[k,])
  trMAS_opth_sopt = mean(Res_trMAS_opth_sopt[k,])
  trMAS_xy_sopt = mean(Res_trMAS_xy_sopt[k,])
  tsopt = mean(Res_tsopt[k,])
  tds = mean(Res_tds[k,])
  tcs = mean(Res_tcs[k,])
  
  print("rmse")
  res_rmse = data.frame(uni=round(uni_rmse,3),
                        sopt=round(sopt_rmse,3),
                        mMAS_xy_uni=round(mMAS_xy_uni_rmse,3),
                        mMAS_xy_sopt=round(mMAS_xy_sopt_rmse,3),
                        mMAS_opth_uni=round(mMAS_opth_uni_rmse,3),
                        mMAS_opth_sopt=round(mMAS_opth_sopt_rmse,3),
                        rMAS_xy_uni=round(rMAS_xy_uni_rmse,3),
                        rMAS_xy_sopt=round(rMAS_xy_sopt_rmse,3),
                        rMAS_opth_uni=round(rMAS_opth_uni_rmse,3),
                        rMAS_opth_sopt=round(rMAS_opth_sopt_rmse,3),
                        ds=round(ds_rmse,3),
                        cs=round(cs_rmse,3))
  print(res_rmse)
  print("NB")
  res_nb = data.frame(uni=round(uni_nb,3),
                        sopt=round(sopt_nb,3),
                        mMAS_xy_uni=round(mMAS_xy_uni_nb,3),
                        mMAS_xy_sopt=round(mMAS_xy_sopt_nb,3),
                        mMAS_opth_uni=round(mMAS_opth_uni_nb,3),
                        mMAS_opth_sopt=round(mMAS_opth_sopt_nb,3),
                        rMAS_xy_uni=round(rMAS_xy_uni_nb,3),
                        rMAS_xy_sopt=round(rMAS_xy_sopt_nb,3),
                        rMAS_opth_uni=round(rMAS_opth_uni_nb,3),
                        rMAS_opth_sopt=round(rMAS_opth_sopt_nb,3),
                        ds=round(ds_nb,3),
                        cs=round(cs_nb,3))
  print(res_nb)
  
  print("NSE")
  res_nse = data.frame(uni=round(uni_nse,3),
                      sopt=round(sopt_nse,3),
                      mMAS_xy_uni=round(mMAS_xy_uni_nse,3),
                      mMAS_xy_sopt=round(mMAS_xy_sopt_nse,3),
                      mMAS_opth_uni=round(mMAS_opth_uni_nse,3),
                      mMAS_opth_sopt=round(mMAS_opth_sopt_nse,3),
                      rMAS_xy_uni=round(rMAS_xy_uni_nse,3),
                      rMAS_xy_sopt=round(rMAS_xy_sopt_nse,3),
                      rMAS_opth_uni=round(rMAS_opth_uni_nse,3),
                      rMAS_opth_sopt=round(rMAS_opth_sopt_nse,3),
                      ds=round(ds_nse,3),
                      cs=round(cs_nse,3))
  print(res_nse)
  
  print("time")
  res_time = data.frame(tuni=round(tuni,3),
                        tmMAS_xy_uni=round(tmMAS_xy_uni,3),
                        tmMAS_opth_uni=round(tmMAS_opth_uni,3),
                        trMAS_xy_uni=round(trMAS_xy_uni,3),
                        trMAS_opth_uni=round(trMAS_opth_uni,3),
                        tsopt=round(tsopt,3),
                        tmMAS_xy_sopt=round(tmMAS_xy_sopt,3),
                        tmMAS_opth_sopt=round(tmMAS_opth_sopt,3),
                        trMAS_xy_sopt=round(trMAS_xy_sopt,3),
                        trMAS_opth_sopt=round(trMAS_opth_sopt,3),
                        ds=round(tds,3),
                        cs=round(tcs,3))
  print(res_time)
  print("########################")
}
