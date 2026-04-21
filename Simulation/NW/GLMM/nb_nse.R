

for(k in 1: length(nseq)){
  uni_nb = sqrt(sum((colMeans(Res_uni[k,,])-c(1,theta0))^2))
  uni_nse = sqrt(mean(rowSums((Res_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_uni[k,,])))^2)))
  
  mMAS_apph_uni_nb = sqrt(sum((colMeans(Res_mMAS_apph_uni[k,,])-c(1,theta0))^2))
  mMAS_apph_uni_nse = sqrt(mean(rowSums((Res_mMAS_apph_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_mMAS_apph_uni[k,,])))^2)))
  
  
  rMAS_apph_uni_nb = sqrt(sum((colMeans(Res_rMAS_apph_uni[k,,])-c(1,theta0))^2))
  rMAS_apph_uni_nse = sqrt(mean(rowSums((Res_rMAS_apph_uni[k,,]-rep(1,simulation)%*%t(colMeans(Res_rMAS_apph_uni[k,,])))^2)))
  
  
  NW_F_nb = sqrt(sum((colMeans(Res_NW_F[k,,])-c(1,theta0))^2))
  NW_F_nse = sqrt(mean(rowSums((Res_NW_F[k,,]-rep(1,simulation)%*%t(colMeans(Res_NW_F[k,,])))^2)))
  
  
  print("NB")
  res_nb = data.frame(uni=round(uni_nb,3),
                      NW_F = round(NW_F_nb,3),
                      rMAS_apph_uni=round(rMAS_apph_uni_nb,3),
                      mMAS_apph_uni=round(mMAS_apph_uni_nb,3))
  print(res_nb)
  
  print("SD")
  res_nse = data.frame(uni=round(uni_nse,3),
                       NW_F = round(NW_F_nse,3),
                       rMAS_apph_uni=round(rMAS_apph_uni_nse,3),
                       mMAS_apph_uni=round(mMAS_apph_uni_nse,3))
  print(res_nse)
  
  print("-------------------------")
}
