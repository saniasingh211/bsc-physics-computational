clc
clear
M = [1:10] * 0.1;
filename = fullfile(TMPDIR, "idkwhat.csv");
csvWrite(M, filename)
