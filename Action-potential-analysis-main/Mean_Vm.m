function [Results] = Mean_Vm()
%[Results] = Mean_Vm()
% Use to display Ephys current clamp data from Vm test, with a ms time base
% To use with the GapFree Protocol, in the I=0 configuration
% Outputs the Mean Vm


FileName=uigetfile('*.abf','Select the Clampex results file');

%   Import Data from File Using Import Function
[Data, Sample_int] = abfload(FileName);
% Initialize variables
n_points=size(Data,1);
Results=zeros(2,1);
% Threshold Action Potential Detection
V_Min_PkAmpl=0;
Min_Pk_Prom=30;
% Ammount of time to remove around AP (in ms)
t_rem=20;

Data_Dupl=Data;
t=1:n_points;
Time_ms=t*Sample_int/1000;


% Set up Figure
figure;
hold on;
plot(Time_ms,Data);

[Amp,Locs]=findpeaks(Data,Time_ms,'MinPeakDistance',1,'MinPeakHeight',V_Min_PkAmpl,'MinPeakProminence',Min_Pk_Prom);
plot(Locs,Amp,'+k');
n_APs=size(Amp,1);

if n_APs>0
    for i=1:n_APs
        LocSp=Locs(1,i);
        t_St=LocSp-t_rem/2;
        p_St=round(t_St*1000/Sample_int);
        t_End=LocSp+t_rem/2;
        p_End=round(t_End*1000/Sample_int);
%        AP_Plot=Time_ms;
%        AP_Plot(:)=NaN;
%        AP_Plot(t_St,t_End)=0;
%        plot(Time_ms,AP_Plot);
        Data_Dupl(p_St:p_End)=NaN;
    end
end
Results(1,1)=mean(Data_Dupl,'omitnan');
Results(2,1)=n_APs/60;

end