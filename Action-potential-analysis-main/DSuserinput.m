function [Data, Sample_int] = DSuserinput()
%DisplaySweeps Use to display Ephys Voltage or current clamp data, with a
%ms time base, and select which sweeps to display

FileName=uigetfile('*.abf','Select the Clampex results file');
prompt={'Selected Sweeps:'};
defAns={'1 3 5'};
answer=inputdlg(prompt,'Input',[1 50],defAns);
selsweep=str2num(answer{1});
%   Import Data from File Using Import Function
[Data, Sample_int] = abfload(FileName);
% Initialize variables
n_sweeps=size(Data, 3);
n_points=size(Data,1);
t=1:n_points;
Time_ms=t*Sample_int/1000;
S=1:n_sweeps;
Sel=ismember(S,selsweep);
figure;
hold on;
for i=1:n_sweeps
    if Sel(i)==1
        plot(Time_ms,Data(:,1,i));
    end
end
hold off;
end