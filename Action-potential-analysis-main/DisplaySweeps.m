function [Data, Time_Export] = DisplaySweeps()
%DisplaySweeps Use to display Ephys Voltage or current clamp data, with a
%ms time base

FileName=uigetfile('*.abf','Select the Clampex results file');
%   Import Data from File Using Import Function
[Data, Sample_int] = abfload(FileName);
% Initialize variables
n_sweeps=size(Data, 3);
n_points=size(Data,1);
t=1:n_points;
Time_ms=t*Sample_int/1000;

figure;
hold on;
for i=1:n_sweeps    
    plot(Time_ms,Data(:,1,i));
end
hold off;
Time_Export=Time_ms.'
end

