function [Av_Level] = Potassium_Test(Data,Sample_int,tstartB,tendB,tstartSS,tendSS)
%Measure_Average_Interval Use to measure Average
%Value in the same place during a sweep

%   Import Data from File Using Import Function
%[Data, Sample_int] = abfload(FileName);
% Initialize variables
n_sweeps=size(Data, 3);
Av_Level=cell(n_sweeps+1,2);
PtStartB=round(tstartB*1000/Sample_int);
PtEndB=round(tendB*1000/Sample_int);
PtStartSS=round(tstartSS*1000/Sample_int);
PtEndSS=round(tendSS*1000/Sample_int);
Av_Level{1,1}='Holding Current at Vhold (pA)';
Av_Level{1,2}='Av Steady State K Current (pA)';
for i=1:n_sweeps
   IntervalB=Data(PtStartB:PtEndB,1,i);
   Av_Level{i+1,1}= mean(IntervalB);
   IntervalSS=Data(PtStartSS:PtEndSS,1,i);
   Av_Level{i+1,2}= mean(IntervalSS);
end

end