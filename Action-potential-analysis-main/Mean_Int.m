function [Av_Level] = Mean_Int(Data, Sample_int,tstart,tend)
%Measure_Average_Interval Use to measure Average
%Value in the same place during a sweep

%   Import Data from File Using Import Function
%[Data, Sample_int] = abfload(FileName);
% Initialize variables
n_sweeps=size(Data, 3);
Av_Level=zeros(n_sweeps,1);
Start_point=round(tstart*1000/Sample_int);
End_point=round(tend*1000/Sample_int);

for i=1:n_sweeps
   Interval=Data(Start_point:End_point,1,i);
   Av_Level(i)= mean(Interval);
end
end