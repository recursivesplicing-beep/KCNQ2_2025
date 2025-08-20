function [Spikes] = SingleAPanalysis(Data,Sample_int,LocAP,Time_ms,Intms,AmpSp,Base,sm,Protocol)
%SingleAPanalysis(Data,Sample_int,Base,locSp,AmpSp,Time_ms,Intms)
%Use to analyze Ephys current clamp data, with a ms time base
%And Extract AP Properties for single AP identified using peakfind

% Initialize variables
Spikes=zeros(1,5);


if Protocol==1
% Start of stimulus
% For 500 ms stimulus
    Start_Stim=112.3;
elseif Protocol==2
% Baseline for 100 ms stimulation
    Start_Stim=43.2;
end

% Record Spike Amplitude and location
Spikes(1,1)=AmpSp-Base;
Spikes(1,2)=LocAP-Start_Stim;
HalfHeight=AmpSp-(Spikes(1,1)/2);
% Smooth Data
Datasm=smooth(Data,sm);
%Differentiate Trace
DiffData=diff(Datasm);
% Smooth Derivative
DiffDatasm=smooth(DiffData,sm);

% Set Important Variables
ErrOFF=0.2;
ErrON=0.2;
DeltaV_Thresh=0.15;


%Get coordinate indices
pPeak=round(LocAP*1000/Sample_int);
pStart=round((LocAP-Intms)*(1000/Sample_int));
pEnd=round((LocAP+Intms)*(1000/Sample_int));


%Extract Entire AP
%n_PointsAP=pEnd-pStart+1;
%Peaks=zeros(n_PointsAP,3);
%Peaks(:,1)=Datasm(pStart:pEnd);
%Peaks(:,2)=Time_ms(pStart:pEnd);
%Peaks(:,3)=DiffDatasm(pStart-1:pEnd-1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%           Falling Phase
% Extract Minimum Voltage after AP (AP end)
[Vm_End,Pt_End]=min(Datasm(pPeak:pEnd));
Pt_End=Pt_End+pPeak;
n_PointsFall=Pt_End-pPeak+1;
Time_ms_End=Time_ms(Pt_End);
%Extract Falling Phase AP
PeakFall=zeros(n_PointsFall,2);
PeakFall(:,1)=Datasm(pPeak:Pt_End);
PeakFall(:,2)=Time_ms(pPeak:Pt_End);
%Interpolate tOFF from AP falling phase
OFFidx=find(abs(PeakFall(:,1)-HalfHeight)<ErrOFF);
while size(OFFidx,1)<1
    ErrOFF=ErrOFF+0.1;
    OFFidx=find(abs(PeakFall(:,1)-HalfHeight)<ErrOFF);
end
if size(OFFidx,1)==1
    t_ms_OFF=PeakFall(OFFidx(1,1),2);
else
    PtOFF=round(mean(OFFidx(:,1)));
    t_ms_OFF=PeakFall(PtOFF,2);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%           Rising Phase
% Extract Minimum Voltage before AP peak(AP start)
[Vm_Start,Pt_Start]=min(Datasm(pStart:pPeak));
Pt_Start=Pt_Start+pStart;
Time_ms_Start=Time_ms(Pt_Start);
%Extract Rising Phase AP
n_PointsRise=pPeak-Pt_Start+1;
PeakRise=zeros(n_PointsRise,3);
PeakRise(:,1)=Datasm(Pt_Start:pPeak);
PeakRise(:,2)=Time_ms(Pt_Start:pPeak);
PeakRise(:,3)=DiffDatasm(Pt_Start:pPeak);
%Interpolate tON from AP rising phase
ONidx=find(abs(PeakRise(:,1)-HalfHeight)<ErrON);
while size(ONidx,1)<1
    ErrON=ErrON+0.1;
    ONidx=find(abs(PeakRise(:,1)-HalfHeight)<ErrON);
end
if size(ONidx,1)==1
    t_ms_ON=PeakRise(ONidx(1,1),2);
else
    PtON=max(ONidx(:,1));
    t_ms_ON=PeakRise(PtON,2);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%           Threshold Vm and Max DiffVm/dt
% Remove areas near the start of stimulus
PeakRise((abs(PeakRise(:,2)-Start_Stim)<0.5),3)=NaN;
% Extract Threshold Vm
% Use minimum Value after it crosses the Threshold DeltaV

PtThresh=find(PeakRise(:,3)>DeltaV_Thresh,1);
Vm_Thr=PeakRise(PtThresh,1);
DiffVm_Thr=PeakRise(PtThresh,3);
Time_ms_Thr=PeakRise(PtThresh,2);
% Extract Maximum Change in Vm
[maxDiffVm, Pt_max]=max(PeakRise(:,3));
Vm_maxDiffVm=PeakRise(Pt_max,1);

figure(1);
plot(Time_ms_Thr,Vm_Thr,'xg');
plot(Time_ms_End,Vm_End,'ok');
plot(Time_ms_Start,Vm_Start,'ok');
plot(t_ms_ON,HalfHeight,'*b');
plot(t_ms_OFF,HalfHeight,'*r');

figure(2);
plot(PeakRise(:,1),PeakRise(:,3));
plot(Vm_Thr,DiffVm_Thr,'o');
plot(Vm_maxDiffVm,maxDiffVm,'+');
%figure(3);
%plot(PeakFall(:,2),PeakFall(:,1));
if isnan(Vm_Thr)==0
    Spikes(1,3)=Vm_Thr;
else
    Spikes(1,3)=NaN;
end
Spikes(1,4)=t_ms_OFF-t_ms_ON;
Spikes(1,5)=maxDiffVm;
end