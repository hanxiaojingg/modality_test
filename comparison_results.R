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

### 12.
n dist  type   nsim   prej median_lam1 median_lam2 median_ratio lam1_greater_100 lam2_greater_100 lam1_greater_than_lam2
<dbl> <chr> <chr> <int>  <dbl>       <dbl>       <dbl>        <dbl>            <dbl>            <dbl>                  <dbl>
  1   200 CL    Power   500 0.434            1           1            1            0.062            0.056                  0.334
2   200 N2    Size    500 0.026         1000        1000            1            0.716            0.75                   0.332
3   200 N2    Power   500 0.558         1000        1000            1            0.584            0.722                  0.17 
4   200 N3    Size    500 0.092        10000        1000            1            0.738            0.794                  0.362
5   200 N3    Power   500 0.638          100        1000            1            0.382            0.606                  0.134
6   200 X2    Size    500 0.0400        1000        1000            1            0.638            0.738                  0.214
7   200 X2    Power   500 0.238         1000        1000            1            0.616            0.712                  0.112

n dist      d type    prej median_lam1 median_lam2 median_ratio lam1_greater_100 lam2_greater_100 lam1_greater_than_lam2
<dbl> <chr> <dbl> <chr>  <dbl>       <dbl>       <dbl>        <dbl>            <dbl>            <dbl>                  <dbl>
  1   800 CL     NA   Power 1              0.1           1            1            0                0                      0.258
2   800 N2      2.4 Size  0.026       1000          1000            1            0.75             0.82                   0.222
3   800 N2      3.5 Power 0.956       1000          1000            1            0.552            0.81                   0.072
4   800 N3      2   Size  0.188       1000          1000            1            0.664            0.724                  0.266
5   800 N3      3.5 Power 0.992        100          1000           10            0.18             0.53                   0.066
6   800 X2     15   Size  0.0240      1000          1000            1            0.656            0.732                  0.18 
7   800 X2     20   Power 0.618       1000          1000            1            0.65             0.756                  0.098

### 13. N3 test size. use fixed lam0 for bootstrap sampling
method        nsim   prej     se median_stat median_crit95 median_diff95 median_pvalue nboot mean_prop_unimodal
<chr>        <int>  <dbl>  <dbl>       <dbl>         <dbl>         <dbl>         <dbl> <int>              <dbl>
  1 A: lam0=1000   300 0.25   0.025     0.000355      0.000635     -0.000260         0.125   295             0.0713
2 B: lam0=100    300 0.227  0.0242    0.000355      0.000715     -0.000348         0.171   295             0.0647
3 C: lam0=1      300 0.21   0.0235    0.000355      0.000734     -0.000376         0.185   295             0.0634
4 D: Oracle      300 0.0467 0.0122    0.000355      0.00110      -0.000634         0.486   295             0.0169

### 14. unimodal cv lam0, use lam0 for bootstrap sampling, but when finding test statistics, using lam1=lam2=C*lam0
## nloop=500
n dist      d type  method  nsim    prej      se median_lam1 median_lam2 median_ratio
1   800 CL     NA   Power C=0.01   500 0.996   0.00282       0.001       0.001            1
2   800 CL     NA   Power C=0.1    500 0.998   0.00200       0.01        0.01             1
3   800 CL     NA   Power C=1      500 0.996   0.00282       0.1         0.1              1
4   800 CL     NA   Power C=10     500 0.928   0.0116        1           1                1
5   800 CL     NA   Power C=100    500 0.688   0.0207       10          10                1
6   800 N2      2.4 Size  C=0.01   500 0.0360  0.00833      10          10                1
7   800 N2      2.4 Size  C=0.1    500 0.0400  0.00876     100         100                1
8   800 N2      2.4 Size  C=1      500 0.0280  0.00738    1000        1000                1
9   800 N2      2.4 Size  C=10     500 0.0160  0.00561   10000       10000                1
10   800 N2      2.4 Size  C=100    500 0.00400 0.00282  100000      100000                1
1   800 N2      3.5 Power C=0.01   500 0.962 0.00855          10          10            1
2   800 N2      3.5 Power C=0.1    500 0.968 0.00787         100         100            1
3   800 N2      3.5 Power C=1      500 0.974 0.00712        1000        1000            1
4   800 N2      3.5 Power C=10     500 0.976 0.00684       10000       10000            1
5   800 N2      3.5 Power C=100    500 0.848 0.0161       100000      100000            1
6   800 N3      2   Size  C=0.01   500 0.07  0.0114           10          10            1
7   800 N3      2   Size  C=0.1    500 0.178 0.0171          100         100            1
8   800 N3      2   Size  C=1      500 0.294 0.0204         1000        1000            1
9   800 N3      2   Size  C=10     500 0.444 0.0222        10000       10000            1
10   800 N3      2   Size  C=100    500 0.39  0.0218       100000      100000            1
1   800 N3      3.5 Power C=0.01   500 0.99    0.00445           1           1            1
2   800 N3      3.5 Power C=0.1    500 0.992   0.00398          10          10            1
3   800 N3      3.5 Power C=1      500 0.996   0.00282         100         100            1
4   800 N3      3.5 Power C=10     500 0.996   0.00282        1000        1000            1
5   800 N3      3.5 Power C=100    500 0.896   0.0137        10000       10000            1
6   800 X2     15   Size  C=0.01   500 0.036   0.00833          10          10            1
7   800 X2     15   Size  C=0.1    500 0.0440  0.00917         100         100            1
8   800 X2     15   Size  C=1      500 0.0360  0.00833        1000        1000            1
9   800 X2     15   Size  C=10     500 0.0180  0.00595       10000       10000            1
10   800 X2     15   Size  C=100    500 0.00800 0.00398      100000      100000            1
11   800 X2     20   Power C=0.01   500 0.582   0.0221           10          10            1
12   800 X2     20   Power C=0.1    500 0.612   0.0218          100         100            1
13   800 X2     20   Power C=1      500 0.666   0.0211         1000        1000            1
14   800 X2     20   Power C=10     500 0.71    0.0203        10000       10000            1
15   800 X2     20   Power C=100    500 0.644   0.0214       100000      100000            1

###N3
n dist      d     C  nsim  prej      se median_lam0 median_lam1 median_lam2 mean_loss_diff mean_pen_diff
800 N3        2 0.001   500 0.042 0.00897        1000           1           1        0.00179     -0.000122
800 N3        2 0.003   500 0.038 0.00855        1000           3           3        0.00167     -0.000141
800 N3        2 0.01    500 0.068 0.0113         1000          10          10        0.00150     -0.000157
median_loss_diff median_pen_diff median_stat median_crit95 median_diff95 median_pvalue prop_unimodal
0.00132      -0.0000224    0.00125        0.00487      -0.00282         0.461         0.008
0.00123      -0.0000216    0.00108        0.00448      -0.00241         0.434         0.008
0.00106      -0.0000289    0.000901       0.00370      -0.00214         0.398         0.006

#### 15. N3 n=800  add knots around tails such that max knots gap<range/K (restricted cv)
      K  nsim   prej mean_nkn mean_stat median_stat median_pvalue
1     8   400 0.05       23.4   0.00385     0.00330         0.342
2    16   400 0.095      29.5   0.00418     0.00364         0.289
3    20   400 0.0475     33.4   0.00391     0.00321         0.358

##### 16 test different penalty
settings = data.frame(
  method = c("A", "B", "C", "D"),
  nk = round(c(6,12,18,6)*n^(1/7)),
  K = c(8,8,8,20)
)
method nk  K nsim mean_nkn mean_maxgap median_lam0_max median_lam0_trace_equiv
A 16  8  500    23.20      11.266           1e+03                   61.08
B 31  8  500    36.50      10.488           1e+06                14023.50
C 47  8  500    51.85      10.062           1e+07                79117.54
D 16 20  500    33.38       8.933           1e+04                  404.40
median_raw_multiplier     MISE    MIAE
1.409e-06 0.001514 0.12085
6.839e-06 0.001235 0.10275
4.883e-06 0.001392 0.09563
9.566e-06 0.001060 0.09678

##### 17. N3 test size  starting nknots 6 vs 8 *n^(1/7) restricted cv
nknots nsim nreject  prej       se median_lam0 median_lam1 median_lam2
16  500      23 0.046 0.009368        1000        1000         100
21  500      15 0.030 0.007629       10000       10000        1000

##### 18. N3 test size  compare K = 8 or 10, 6*n^(1/7)nknots
K nsim  prej      se median_lam0 median_lam1 median_lam2
8  500  0.054 0.01011        1000        1000         100
10  500 0.062 0.01078        1000        1000         100

##### 19. test different C values and eps values (epsreate=2/7)
#n=800
dist  type           rule knot_mult nknots eps eps_actual nsim nreject   prej       se median_lam1 median_lam2
X2 Power    fixed_ratio         6     16   0          0  400     210 0.5250 0.024969         100          10
N3  Size    fixed_ratio         6     16   0          0  400      16 0.0400 0.009798        1000         100
X2 Power     restricted         6     16   0          0  400     206 0.5150 0.024989         100          10
N3  Size     restricted         6     16   0          0  400      17 0.0425 0.010086        1000         100
X2 Power shared_bimodal         6     16   0          0  400     249 0.6225 0.024238         100         100
N3  Size shared_bimodal         6     16   0          0  400     139 0.3475 0.023809        1000        1000
X2 Power    fixed_ratio         8     21   0          0  400     198 0.4950 0.024999        1000         100
N3  Size    fixed_ratio         8     21   0          0  400      20 0.0500 0.010897       10000        1000
X2 Power     restricted         8     21   0          0  400     190 0.4750 0.024969        1000          10
N3  Size     restricted         8     21   0          0  400      21 0.0525 0.011152       10000        1000
X2 Power shared_bimodal         8     21   0          0  400     245 0.6125 0.024359        1000        1000
N3  Size shared_bimodal         8     21   0          0  400     133 0.3325 0.023555       10000       10000

dist  type        rule knot_mult   C eps eps_actual nsim nreject   prej      se median_lam1 median_lam2
X2 Power fixed_ratio         6 0.01 0.0    0.00000  400     174 0.4350 0.024788         100           1
N3  Size fixed_ratio         6 0.01 0.0    0.00000  400      12 0.0300 0.008529        1000          10
X2 Power fixed_ratio         6 0.10 0.0    0.00000  400     210 0.5250 0.024969         100          10
N3  Size fixed_ratio         6 0.10 0.0    0.00000  400      16 0.0400 0.009798        1000         100
X2 Power fixed_ratio         6 0.01 0.1    0.01481  400     189 0.4725 0.024962         100           1
N3  Size fixed_ratio         6 0.01 0.1    0.01481  400      12 0.0300 0.008529        1000          10
X2 Power fixed_ratio         6 0.10 0.1    0.01481  400     221 0.5525 0.024862         100          10
N3  Size fixed_ratio         6 0.10 0.1    0.01481  400      17 0.0425 0.010086        1000         100

dist  type        rule knot_mult   C eps eps_actual nsim nreject   prej      se median_lam1 median_lam2
X2 Power fixed_ratio         6 0.1 0.2    0.02962  400     232 0.5800 0.02468         100          10
N3  Size fixed_ratio         6 0.1 0.2    0.02962  400      17 0.0425 0.01009        1000         100
X2 Power fixed_ratio         6 0.1 0.3    0.04443  400     240 0.6000 0.02449         100          10
N3  Size fixed_ratio         6 0.1 0.3    0.04443  400      17 0.0425 0.01009        1000         100

dist  type        rule knot_mult   C eps eps_actual nsim nreject  prej       se median_lam1 median_lam2
X2 Power fixed_ratio         6 0.1 0.3    0.04443 1000     607 0.607 0.015445         100          10
N3  Size fixed_ratio         6 0.1 0.3    0.04443 1000      45 0.045 0.006556        1000         100
X2 Power fixed_ratio         6 0.1 0.4    0.05924 1000     630 0.630 0.015268         100          10
N3  Size fixed_ratio         6 0.1 0.4    0.05924 1000      47 0.047 0.006693        1000         100

dist  type        rule knot_mult   C eps eps_actual nsim nreject    prej       se median_lam1 median_lam2
X2 Power fixed_ratio         6 0.1 0.5    0.07405  800     502 0.62750 0.017093         100          10
N2  Size fixed_ratio         6 0.1 0.5    0.07405  800      24 0.03000 0.006031        1000         100
N3  Size fixed_ratio         6 0.1 0.5    0.07405  800      40 0.05000 0.007706        1000         100
X22  Size fixed_ratio         6 0.1 0.5    0.07405  800      32 0.04000 0.006928         100          10
X2 Power fixed_ratio         6 0.1 0.6    0.08886  800     525 0.65625 0.016792         100          10
N2  Size fixed_ratio         6 0.1 0.6    0.08886  800      26 0.03250 0.006269        1000         100
N3  Size fixed_ratio         6 0.1 0.6    0.08886  800      41 0.05125 0.007796        1000         100
X22  Size fixed_ratio         6 0.1 0.6    0.08886  800      32 0.04000 0.006928         100          10

dist eps eps_actual nsim nreject    prej       se median_lam1 median_lam2 mean_final_knots mean_seconds
EG 0.7     0.1037  800      16 0.02000 0.004950       1e+05       10000            21.53        8.312
N2 0.7     0.1037  800      26 0.03250 0.006269       1e+03         100            20.16       10.987
N3 0.7     0.1037  800      42 0.05250 0.007885       1e+03         100            23.26       30.038
X2 0.7     0.1037  800      30 0.03750 0.006717       1e+03         100            20.68       15.133
EG 0.8     0.1185  800      14 0.01750 0.004636       1e+05       10000            21.53        8.319
N2 0.8     0.1185  800      27 0.03375 0.006385       1e+03         100            20.16       10.966
N3 0.8     0.1185  800      44 0.05500 0.008060       1e+03         100            23.26       30.029
X2 0.8     0.1185  800      33 0.04125 0.007031       1e+03         100            20.68       15.136
N3 800 2 1200 400 0.1 0.8     0.1185      56 0.04667 0.006089  0.03544  0.06018             0.01667
N3 800 2 2000 400 0.1 0.8     0.1185     107 0.0535 0.005032  0.04405  0.06429              0.0155
N3 800 2 4000 400 0.1 0.8     0.1185     193 0.04825 0.003388  0.04182  0.05535
### n=200
dist  type        rule knot_mult   C eps eps_actual nsim nreject    prej       se median_lam1 median_lam2
X2 Power fixed_ratio         6 0.1 0.5      0.110  800     171 0.21375 0.014494         100          10
N2  Size fixed_ratio         6 0.1 0.5      0.110  800      23 0.02875 0.005908        1000         100
N3  Size fixed_ratio         6 0.1 0.5      0.110  800      21 0.02625 0.005653       10000        1000
X22  Size fixed_ratio         6 0.1 0.5      0.110  800      35 0.04375 0.007232         100          10
X2 Power fixed_ratio         6 0.1 0.6      0.132  800     184 0.23000 0.014879         100          10
N2  Size fixed_ratio         6 0.1 0.6      0.132  800      28 0.03500 0.006498        1000         100
N3  Size fixed_ratio         6 0.1 0.6      0.132  800      21 0.02625 0.005653       10000        1000
X22  Size fixed_ratio         6 0.1 0.6      0.132  800      36 0.04500 0.007329         100          10
