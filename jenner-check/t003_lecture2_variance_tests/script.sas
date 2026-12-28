data CU;
	input BATCH$ MEASUREMENT@@;
	datalines;
1 102 1 104 1 102 1 97 1 99
1 101 1 103 1 98 1 96 1 97
2 99 2 97 2 99 2 100 2 99
2 96 2 99 2 98 2 97 2 98
	;
run;


proc freq data=cu;
table batch;
run;

proc ttest data=CU;
	class BATCH;
	var MEASUREMENT;
run;

data Fval;
 qU2=quantile('F',0.975,9,9);
 qL2=quantile('F',0.025,9,9);
 qU=quantile('F',0.95,9,9);
 qL=quantile('F',0.05,9,9);
 pU=1-cdf('F',5.360,9,9);
 pL=cdf('F',5.360,9,9);
 test=quantile('CHISQ',0.95,1);
run;

ods select Bartlett;
proc glm data=CU;
	class BATCH;
	model MEASUREMENT = BATCH;
	means BATCH / hovtest=BARTLETT;
run;

ods select HOVFTest;
proc glm data=CU;
	class BATCH;
	model MEASUREMENT = BATCH;
	means BATCH / hovtest=Levene;
run;

ods select HOVFTest;
proc glm data=CU;
	class BATCH;
	model MEASUREMENT = BATCH;
	means BATCH / hovtest=BF;
