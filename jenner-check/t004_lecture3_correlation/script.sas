data GRADES;
	input ID PRE EXAM @@;
	datalines;
1 8 8 2 7 6.9 3 7.3 7 4 6.5 6.4 5 7.5 6.8
6 7.1 7 7 7.5 6.9 8 8.3 8.4 9 7 7.3 10 7.2 6.5
11 7.1 7 12 7 7.4 13 6.9 7.4 14 6.8 6.5 15 7.5 7.2
	;
run;
proc corr DATA=GRADES pearson;
	var PRE EXAM;
run;

proc corr data=GRADES pearson fisher(biasadj=no);
	var PRE EXAM;
run;

data GRADES;
	set GRADES;
	PRE_A = (PRE>7);
	EXAM_A = (EXAM>7);
run;

proc corr data=GRADES pearson;
	var PRE_A EXAM_A;
run;

proc freq data=GRADES;
	tables PRE_A*EXAM_A/chisq;
run;

proc corr data=GRADES spearman;
	var PRE EXAM;
run;

proc corr data=GRADES kendall;
	var PRE EXAM;
run;
