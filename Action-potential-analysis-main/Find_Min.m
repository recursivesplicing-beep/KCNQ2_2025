function [Ampl] = Find_Min(Data,Sample_int,tstart,tend)
%Find_Min Use to measure Minimum Amplitude and position
%Value in the same place during a sweep

%   Import Data from File Using Import Function
%[Data, Sample_int] = abfload(FileName);
% Initialize variables
n_sweeps=size(Data, 3);
Ampl=cell(n_sweeps+1,2);
Ampl{1,1}='Na Current Min Amplitude (pA) Abs';
Ampl{1,2}='Peak Location (pt)';
Start_point=round(tstart*1000/Sample_int);
End_point=round(tend*1000/Sample_int);

for i=1:n_sweeps
   Interval=Data(Start_point:End_point,1,i);
   [MinAmp Ind]= min(Interval);
   Ampl{i+1,1}=MinAmp;
   Ampl{i+1,2}=Ind+Start_point;
end

end