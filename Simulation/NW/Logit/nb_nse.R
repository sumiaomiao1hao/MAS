
for (k in 1:length(nseq)) {
  uni_nb = sqrt(sum((colMeans(Res_uni[k,,])-theta0)^2))
  uni_nse = sqrt(mean(rowSums((Res_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_uni[k,,])))^2)))

  mMAS_opth_uni_nb = sqrt(sum((colMeans(Res_mMAS_opth_uni[k,,])-theta0)^2))
  mMAS_opth_uni_nse = sqrt(mean(rowSums((Res_mMAS_opth_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_opth_uni[k,,])))^2)))

  rMAS_opth_uni_nb = sqrt(sum((colMeans(Res_rMAS_opth_uni[k,,])-theta0)^2))
  rMAS_opth_uni_nse = sqrt(mean(rowSums((Res_rMAS_opth_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_opth_uni[k,,])))^2)))

  NW = sqrt(sum((colMeans(Res_NW[k,,])-theta0)^2))
  NW = sqrt(mean(rowSums((Res_NW[k,,]-rep(1,simulation)%*%t(colMeans(Res_NW[k,,])))^2)))

  print("NB")
  res_nb = data.frame(uni=round(uni_nb,3),
                      mMAS_opth_uni=round(mMAS_opth_uni_nb,3),
                      rMAS_opth_uni=round(rMAS_opth_uni_nb,3),
                      NW = round(NW,3))
  print(res_nb)

  print("NSE")
  res_nse = data.frame(uni=round(uni_nse,3),
                       mMAS_opth_uni=round(mMAS_opth_uni_nse,3),
                       rMAS_opth_uni=round(rMAS_opth_uni_nse,3),
                       NW = round(NW,3))
  print(res_nse)
}

