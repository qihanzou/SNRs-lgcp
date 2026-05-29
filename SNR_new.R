library(readxl)
library(spatstat)
library(spatstat.geom)
library(spatstat.explore)
df <- read_excel("C:/Users/qihan/Desktop/SNRs_LGCP/SNRs_data.xlsx", sheet = "Sheet1")
df$SII_Ha_lab <- ifelse(df$SII_Ha == "no" | is.na(df$SII_Ha), 0, 1)
df$OI_lab     <- ifelse(df$OI == "no" | is.na(df$OI), 0, 1)
df$Vel_lab    <- ifelse(df$Vel == "no" | is.na(df$Vel), 0, 1)
# we include the young SNRs. 
sum(df$SII_Ha_lab)
sum(df$OI_lab)
sum(df$Vel_lab)
dim(df) # 366

To_xy_coor = function(RA, DEC, RA_gal = 204.2516509, 
                      DEC_gal = -29.86547, PA_gal = 54, 
                      i_gal = 12.50496329, D_gal = 4.89778819){
  RA = RA - RA_gal
  DEC = DEC - DEC_gal
  PA = PA_gal*pi/180
  i  = i_gal*pi/180
  x = RA*cos(PA) - DEC*sin(PA)
  y = DEC*cos(PA) + RA*sin(PA)
  x = x /cos(i)
  x = x*pi/180*D_gal*1000
  y = y*pi/180*D_gal*1000
  xy_coor = cbind(x,y)
  return(xy_coor)
}

gal_coor = To_xy_coor(df$RAdeg, df$DEdeg, RA_gal = 204.2516509, DEC_gal = -29.86547, PA_gal = 54, i_gal = 12.50496329, D_gal = 4.89778819)
df$X <- gal_coor[,1]
df$Y <- gal_coor[,2]
plot(df$X, df$Y, main = "All potential SNRs", xlab = "X coordinate (kpc)", ylab = "Y coordinate (kpc)")
W <- owin(xrange = range(df$X, na.rm = TRUE), yrange = range(df$Y, na.rm = TRUE))


# range(df$X, na.rm = TRUE)
# range(df$Y, na.rm = TRUE)

# create Circular window
W <- disc(radius = 9.1, centre = c(0, 0))





marks = data.frame(
  Source = df$Source,
  Dia = df$Dia,
  GCD = df$GCD,
  SII_Ha_lab = df$SII_Ha_lab,
  OI_lab = df$OI_lab,
  Vel_lab = df$Vel_lab
)
# Create the point pattern data set:
pp <- ppp(df$X, df$Y, window = W, marks = marks)
plot(density(pp))


# A list of covariate images (im objects), all defined on the same window:
dist_field_im <- as.im(function(x,y){ sqrt(x^2 + y^2)}, W, dimyx=256)


data_confirm = unmark(pp[pp$marks$SII_Ha_lab == 1])  # 240 confirmed SNRs
plot(data_confirm)


mean(dist(c(data_confirm$x, data_confirm$y)))

fit <- ppm(data_confirm ~ 1 + dist_field_im, interaction = Geyer(r = 0.2, sat = 5))
summary(fit)

plot(fit, how = "image", se = FALSE)
predict(fit, type = "trend") # compute the fitted intensity but what is the diff trend and cif?
predict(fit, type = "cif", ngrid = 256)
fitted(fit) #compute the fitted intensity at data points



data_unconfirmed = unmark(pp[pp$marks$SII_Ha_lab == 0])

newppp <- ppp(data_unconfirmed$x, data_unconfirmed$y, window = data_unconfirmed$window)   # create a tiny point pattern of new points


plot(data_confirm$x,data_confirm$y)
points(data_unconfirmed$x,data_unconfirmed$y, col = "red")





# CIF values at new locations (conditional on the original data in fit)
cif_vals <- predict(fit, type = "cif", locations = newppp)

# compare to CIF distribution at observed points
cif_at_data <- fitted(fit)   # cif at every observed point in X

summary(cif_vals)
summary(cif_at_data)

# get percentile of each new CIF relative to fitted pattern's CIFs
percentile <- sapply(cif_vals, function(v) mean(cif_at_data <= v))
dadada = data.frame(data_unconfirmed$x,data_unconfirmed$y, cif=cif_vals, percentile=percentile)




data_SII_Ha_lab0 = pp[pp$marks$SII_Ha_lab == 0]
data1 = unmark(data_SII_Ha_lab0[data_SII_Ha_lab0$marks$OI_lab == 1])
data2 = unmark(data_SII_Ha_lab0[data_SII_Ha_lab0$marks$Vel_lab == 1])


cutoff = 0.6
cif_im <- predict(fit, type = "cif")
plot(log(cif_im), main = "Papangelou Conditional Intensity (Geyer Model)")
points(data1$x, data1$y, col = "blue")
points(data2$x, data2$y, col = "grey")
points(x = data_confirm$x, y = data_confirm$y, pch = 16, cex = 0.1)
points(x = data_unconfirmed$x, y = data_unconfirmed$y, pch = 16, cex = 0.1, col = "green")
points(x = data_unconfirmed$x[dadada$percentile>cutoff], y = data_unconfirmed$y[dadada$percentile>cutoff], pch = 16, cex = 0.1, col = "#CCFFCC")



sum(dadada$percentile>cutoff)

