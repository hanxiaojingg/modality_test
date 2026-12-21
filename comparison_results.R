#### 1. test on different eps vs other methods #####
######### cv to choose lambda2 #########
######### set lambda1 = lambda2 ########
## eps = 0, 0.01, 0.02 * n^(-1/7)
## nloop = 1000 nknots = 6*n^(1/7)

## N2 n = 200
  method    `d=2`  `d=2.4`  `d=3`   `d=3.5``d=4`
1 Our0    0.0360  0.0400   0.174     0.532 0.881
2 Our0.01 0.0320  0.0450   0.179     0.539 0.882
3 Our0.02 0.03    0.049    0.175     0.531 0.889
4 SI      0.00200 0.001000 0.00300   0.026 0.174
5 HY      0.0340  0.072    0.392     0.846 0.992
6 FM      0.02    0.066    0.466     0.904 0.997
7 HH      0.00300 0.00300  0.0720    0.352 0.763
8 CH      0.079   0.165    0.462     0.814 0.974
9 ACR     0.047   0.069    0.255     0.661 0.943

## N2 n = 800
  method    `d=2` `d=2.4` `d=3`
1 Our0    0.0300  0.0410  0.353
2 Our0.01 0.0280  0.0430  0.367
3 Our0.02 0.0270  0.043   0.365
4 SI      0.00200 0.00400 0.356
5 HY      0.0400  0.091   0.847
6 FM      0.0190  0.059   0.829
7 HH      0       0.00300 0.121
8 CH      0.0820  0.151   0.782
9 ACR     0.0430  0.0580  0.542

## N3 n = 200
 method  `d=2` `d=2.5` `d=3.5`
1 Our0     0.04    0.08    0.63
2 Our0.01  0.04    0.07    0.62
3 Our0.02  0.04    0.08    0.63
4 SI       0       0       0   
5 HY       0.06    0.05    0.05
6 FM       0.86    0.78    0.63
7 HH       0       0.01    0.43
8 CH       0.03    0.13    0.85
9 ACR      0.08    0.2     0.89

## X2 n = 200
  method  `d=15` `d=20` `d=25`
1 Our0    0.0510  0.249  0.75 
2 Our0.01 0.0530  0.247  0.769
3 Our0.02 0.0530  0.25   0.762
4 SI      0       0.018  0.121
5 HY      0.05    0.499  0.952
6 FM      0.215   0.89   1    
7 HH      0.0120  0.188  0.739
8 CH      0.216   0.683  0.983
9 ACR     0.094   0.425  0.91 

## X2 n = 800 (nloop=200)
 method  `d=15` `d=17` `d=19`
1 Our0    0.04   0.11     0.33
2 Our0.01 0.0300 0.1      0.36
3 Our0.02 0.04   0.09     0.36
4 SI      0      0.04     0.3 
5 HY      0.06   0.34     0.76
6 FM      0.27   0.69     0.93
7 HH      0      0.0100   0.19
8 CH      0.21   0.5      0.84
9 ACR     0.07   0.27     0.64

### findings: 
### our test size is overall good, but the power is too low compared to some method
### need to improve power without increase the test size



############# 2. test on different lambda values ########
####### no cross validation #######
####### fixed same lambda1 and lambda2
####### eps=0, nloop=1000 nknots=6*n^(1/7)
## X2 d = 20 (power) n = 200
lam reject
1 1e-03  0.182
2 1e-02  0.177
3 1e-01  0.185
4 1e+00  0.183
5 1e+01  0.204
6 1e+02  0.215
7 1e+03  0.274
8 1e+04  0.381
9 1e+05  0.337
cv 0.25

## X2 d = 20 (power) n = 800
   lam  reject
1 1e-03  0.509
2 1e-02  0.511
3 1e-01  0.511
4 1e+00  0.525
5 1e+01  0.560
6 1e+02  0.582
7 1e+03  0.640
8 1e+04  0.814
9 1e+05  0.934
cv  0.6073333

## X2 d = 15 (test size) n = 200
    lam reject
1 1e-03  0.042
2 1e-02  0.045
3 1e-01  0.043
4 1e+00  0.040
5 1e+01  0.037
6 1e+02  0.041
7 1e+03  0.038
8 1e+04  0.026
9 1e+05  0.006

## X2 d = 15 (test size) n = 800
   lam reject
1 1e-03  0.039
2 1e-02  0.038
3 1e-01  0.034
4 1e+00  0.040
5 1e+01  0.038
6 1e+02  0.040
7 1e+03  0.032
8 1e+04  0.042
9 1e+05  0.006

## N3 d = 2 (test size) n = 200
lam reject
1 1e-02  0.029
2 1e-01  0.031
3 1e+00  0.030
4 1e+01  0.026
5 1e+02  0.022
6 1e+03  0.115
7 1e+04  0.263
8 1e+05  0.365
9 1e+06  0.360

## N3 d = 3.5 (power) n = 200
lam reject
1 1e-03  0.480
2 1e-02  0.481
3 1e-01  0.486
4 1e+00  0.482
5 1e+01  0.537
6 1e+02  0.621
7 1e+03  0.765
8 1e+04  0.688
9 1e+05  0.377

## N3 d = 3 (power) n = 200
cv = 0.347

## N3 d = 3.5 (power) n = 800
lam reject
1 1e-03  0.986
2 1e-02  0.986
3 1e-01  0.987
4 1e+00  0.988
5 1e+01  0.989
6 1e+02  0.999
7 1e+03  1.000
8 1e+04  1.000
9 1e+05  0.717

## N3 d = 3 (power) n = 800
lam reject
1 1e-03  0.563
2 1e-02  0.565
3 1e-01  0.570
4 1e+00  0.583
5 1e+01  0.634
6 1e+02  0.728
7 1e+03  0.868
8 1e+04  0.938
9 1e+05  0.671

## N3 d=2 (test size) n = 800
lam reject
1 1e-02  0.025
2 1e-01  0.026
3 1e+00  0.024
4 1e+01  0.019
5 1e+02  0.020
6 1e+03  0.250
7 1e+04  0.635
8 1e+05  0.785
9 1e+06  0.723

## N2 n=200 (power) d=3
lam reject
1 1e-03  0.110
2 1e-02  0.111
3 1e-01  0.106
4 1e+00  0.120
5 1e+01  0.135
6 1e+02  0.161
7 1e+03  0.196
8 1e+04  0.172
9 1e+05  0.010

## N2 n=200 (power) d=3.5
lam reject
1 1e-03  0.387
2 1e-02  0.402
3 1e-01  0.392
4 1e+00  0.425
5 1e+01  0.460
6 1e+02  0.514
7 1e+03  0.595
8 1e+04  0.681
9 1e+05  0.200

## N2 n=800 (test size) d=2.4
lam reject
1 1e-02  0.029
2 1e-01  0.027
3 1e+00  0.024
4 1e+01  0.026
5 1e+02  0.023
6 1e+03  0.021
7 1e+04  0.017
8 1e+05  0.001
9 1e+06  0.000

##claw n =200
lam reject
1 1e-04  0.451
2 1e-03  0.453
1 1e-02  0.444
2 1e-01  0.438
3 1e+00  0.406
4 1e+01  0.248
5 1e+02  0.065
6 1e+03  0.028
7 1e+04  0.029
8 1e+05  0.024
9 1e+06  0.039

##claw n=800
lam reject
1   0  0.999
1 1e-04  0.999
2 1e-03  0.999
3 1e-02  0.999
4 1e-01  0.999
1   1      1

#### findings:
#### within certain range, larger lambda increases power and test size stays
#### but different distribution has different 'optimal' lambda
#### need to investiage lambda more


#### 3. cross validation for both fits, use two lambdas ####
#### nloop = 1000 nknots = 6*n^(1/7) eps=0
## N2 n = 200
d reject
1 1.0  0.025
2 2.4  0.042
3 3.5  0.553
##N2 n=800
1 2.0  0.020
2 2.4  0.031
3 3.0  0.397
##N3 n=800
d reject
1 2.0  0.097
2 2.4  0.114
3 3.5  0.670

### findings:
### power increased a bit compared to previous methods
### but test size for N3 is too big


#### 4. cv to find lambdas, then use the lambda with smaller cv_crit for both fits ###
#### nloop = 1000 nknots = 6*n^(1/7) eps=0
### N2 n = 200
d reject
1 2.0  0.010
2 2.4  0.031
3 3.5  0.575
## N2 n=800
1 2.0  0.007
2 2.4  0.029
3 3.0  0.420
## N3 n=200
1 2.0  0.200
2 2.5  0.165
3 3.5  0.651
## N3 n=800
1 2.0  0.307
2 2.5  0.181
3 3.5  0.995
## X2 n=800
d reject
1 15  0.020
2 17  0.070
3 19  0.347

### findings:
### power is slightly bigger than simulation study #1
### but the test size for N3 is way too big!!


##### 5. double check the test size when using a fixed lambda for both fits
###N3 n=800
lam reject
1 1e-03  0.044
2 1e+00  0.042
3 1e+02  0.034

### findings: fixed lambda should not make the test size that big, how come the simulation study #4 have such big test size?


#### 6. use cv to find lambda1, then select lambda2 using cv from the candidate set smaller than lambda2, so the selected lambda2 is strictly smaller than lambda1
## N3 n=800
2  0.045
3  0.613
3.5  0.997
## N3 n=200
2  0.029
3  0.193
3.5  0.532

## N2 n=800
2.0  0.025
2.4  0.022
3.0  0.307
## N2 n=200
d reject
2.0  0.010
2.4  0.035
3.0  0.129

###findings:
### test size is good! but the power is lower than simulation study #1

###lambda1>lambda2 cv eps=n^(-2/7)/3
#N3 n=200
d reject
1 2.0  0.034
2 3.5  0.639

###### 7. use cv to select lambda1, then choose lambda2 = 0.1*lambda1 without cv
## N2 n=200
1 2.0  0.006
2 2.4  0.028
3 3.0  0.126
#N3 n=200
3.5  0.535

###findings: the power is even smaller


###### 8. use cv to select lambda1, then choose lambda2 = C*lambda1 without cv, restricted CV means cv selects lambda1 and cv selects lambda2 < lambda1
n dist      d type  `C=0.1` `C=0.2` `Restricted CV`
1   200 CL     NA   Power   0.413   0.404           0.454
2   200 N2      2.4 Size    0.025   0.024           0.025
3   200 N2      3.5 Power   0.447   0.496           0.444
4   200 N3      2   Size    0.028   0.044           0.032
5   200 N3      3.5 Power   0.524   0.551           0.521
6   200 X2     15   Size    0.028   0.031           0.035
7   200 X2     20   Power   0.171   0.198           0.169

n dist      d type  `C=0.1` `C=0.2` `Restricted CV`
1   800 N2      2.4 Size    0.018   0.02            0.02 
2   800 N3      2   Size    0.053   0.073           0.054
3   800 X2     15   Size    0.025   0.026           0.027

n dist      d type  `C=1`
1   800 N2      2.4 Size  0.028
2   800 N3      2   Size  0.35 
3   800 X2     15   Size  0.026

## add epsilon esp=0.1*(-2/7)
n dist      d type  `C=0.1` `C=0.2` `Restricted CV`
1   800 N2      2.4 Size    0.02    0.029           0.027
2   800 N3      2   Size    0.066   0.102           0.064
3   800 X2     15   Size    0.017   0.02            0.025

### findings:
### the test size is okay when C is small or restricted CV, but power is low
### make lambda2 = cv selected lambda1 not work, the tes size for N3 is too big
### tried add eps to make power larger, but test size got inflated for N3


#### 9. cv selects lambda2, then make lamda1=C*lambda2 without cv
n dist      d type  `C=10` `C=50` `Restricted CV`
1   800 N2      2.4 Size   0.108  0.314           0.108
2   800 N3      2   Size   0.482  0.688           0.478
3   800 X2     15   Size   0.31   0.58            0.306

### finding: rediculously large test size

###### 10. move back to restricted CV (lambda2 < lambda1) using wider range of candidates:lam 10^(-3:6)  (nloop=500)
n dist      d type  `Restricted CV`
1   800 CL     NA   Power           1    
2   800 N2      2.4 Size            0.022
3   800 N2      3.5 Power           0.94 
4   800 N3      2   Size            0.034
5   800 N3      3.5 Power           0.992
6   800 X2     15   Size            0.032
7   800 X2     20   Power           0.47 

n dist      d type  `Restricted CV`
1   200 CL     NA   Power           0.456
2   200 N2      2.4 Size            0.025
3   200 N2      3.5 Power           0.447
4   200 N3      2   Size            0.03 
5   200 N3      3.5 Power           0.525
6   200 X2     15   Size            0.041
7   200 X2     20   Power           0.172

#### findings:
#### test size is good, the power is slightly bigger, but still very low
#

### 11. cv for both fits 10^(-5:6) nloop=500
n dist      d       type   prej median_lam1 median_lam2 median_ratio lam1_greater_100  lam2_greater_100 lam1_greater_than_lam2
1   800 CL     NA   Power 1              0.1           1            1            0                0                      0.258
2   800 N2      2.4 Size  0.026       1000          1000            1            0.75             0.82                   0.222
3   800 N2      3.5 Power 0.956       1000          1000            1            0.552            0.81                   0.072
4   800 N3      2   Size  0.188       1000          1000            1            0.664            0.724                  0.266
5   800 N3      3.5 Power 0.992        100          1000           10            0.18             0.53                   0.066
6   800 X2     15   Size  0.0240      1000          1000            1            0.656            0.732                  0.18 
7   800 X2     20   Power 0.618       1000          1000            1            0.65             0.756                  0.098

n dist      d       type    prej median_lam1 median_lam2 median_ratio lam1_greater_100 lam2_greater_100 lam1_greater_than_lam2
1   200 CL     NA   Power 0.434            1           1            1            0.062            0.056                  0.334
2   200 N2      2.4 Size  0.026         1000        1000            1            0.716            0.75                   0.332
3   200 N2      3.5 Power 0.558         1000        1000            1            0.584            0.722                  0.17 
4   200 N3      2   Size  0.092        10000        1000            1            0.738            0.794                  0.362
5   200 N3      3.5 Power 0.638          100        1000            1            0.382            0.606                  0.134
6   200 X2     15   Size  0.0400        1000        1000            1            0.638            0.738                  0.214
7   200 X2     20   Power 0.238         1000        1000            1            0.616            0.712                  0.112



