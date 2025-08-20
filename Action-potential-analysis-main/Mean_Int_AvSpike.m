function [Av_Level] = Mean_Int_AvSpike(Data, Sample_int,tstart,tend,tspike)
%Mean_Int_AvSpike(Data, Sample_int,tstart,tend,tspike) 
%Use to measure Average Value in a single sweep
%Avoiding data during spikes (Blank 30 ms)

%   Import Data from File Using Import Function
%[Data, Sample_int] = abfload(FileName);
% Initialize variables
Start_point=round(tstart*1000/Sample_int);
End_point=round(tend*1000/Sample_int);

Interval=Data(Start_point:End_point,1);
for i=1:size(tspike,2);
    tpeak=tspike(1,i);
    if (tpeak>(tstart-15) && tpeak<(tend+15))
        Data(round((tpeak-5)*1000/Sample_int):round((tpeak+5)*1000/Sample_int))=NaN;
        Interval=Data(Start_point:End_point,1);
    end    
end
Av_Level= mean(Interval,'omitnan');

end