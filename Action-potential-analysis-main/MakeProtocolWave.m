function [Voltage] = MakeProtocolWave(Data,HoldingV)
%Produces Voltage Wave

n_sweeps=size(Data,3);
Voltage=zeros(n_sweeps,1);
Voltage(1,1)=HoldingV-20;
for i=2:n_sweeps
    Voltage(i,1)=Voltage(i-1,1)+10;
end

end