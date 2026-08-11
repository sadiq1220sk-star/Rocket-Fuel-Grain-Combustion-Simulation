function [impulseTotal,impulseSpecific,meop,avgChamberPressure,maxThrust,avgThrust,exitVelocity,burnTime,maxMassFlux,motorClass,pressureRatio,ratioPortThroat,propWeight,volumetricLoadingFraction,optimumAreaMEOP,innerToThroat,exitMachNumber] = testCode2(grainNum,grainLength,grainInnerDiameter,grainOuterDiameter,throatDiameter)
%Constants
charVelocity = 5020; %ft/s
burnRateCoef = 0.0375;
burnRateExp = 0.3;
propellantDensity = 0.0018;
stagTemp = 4700;
propGasCoefficient= 2000; %lbf ft/(slugs R)
specificHeatRatio= 1.2;
accelerationOfGravity = 32.2; %ft/s^2
ambPressure = 14.7; %psi
distanceStep = 0.000; %inches
%Bates Geometric Length Values
grainStackLength = grainNum*grainLength;
innerRadius = grainInnerDiameter/2 ;
outerRadius = grainOuterDiameter/2;
chamberVolume = (pi)*(outerRadius^2)*grainStackLength;
%Bates Grain Geometric Values
innerArea = (pi)*(innerRadius+distanceStep)*2;
outerArea = pi*(outerRadius)*2;
%Output Vectors
eThrustVec = [];
cPressureVec = [];
eMachNumVec = [];
timeStepVec = [];
massFlowVec = [];
massFluxVec = [];
surfaceAreaVec = [];
timePointVec = [];
%Steps/counters
distanceStep = 0;
counter = 1;
meop = 0;
%Specific Motor Areas
portArea=(pi)*(grainInnerDiameter/2)^2;
%throatArea = pi*(throatDiameter/2)^2;
throatArea = 3.1416
propMass = propellantDensity*((pi*(outerRadius^2)*grainStackLength)-(pi*(innerRadius^2)*grainStackLength));

while distanceStep+innerRadius <= outerRadius
   %Burn Surface Area
   burnSurfaceArea = (2*pi*(innerRadius+distanceStep))*grainNum*(grainLength-2*distanceStep)+2*(pi*(outerRadius^2)-pi*(innerRadius+distanceStep)^2);
   surfaceAreaVec(counter) = burnSurfaceArea;
   %Chamber Pressure
   burnThroatRatio = burnSurfaceArea/throatArea;
   chamberPressure = (burnThroatRatio * charVelocity * burnRateCoef * propellantDensity)^(1 / (1 - burnRateExp));
   cPressureVec = [cPressureVec chamberPressure];
   if chamberPressure > meop
	    meop = chamberPressure;
   end
   %Burn Rate
   burnRate = burnRateCoef*(chamberPressure)^burnRateExp;
   %Mass Flow Rate
   massFlowRate = propellantDensity*burnSurfaceArea*burnRate;
   massFlowVec = [massFlowVec massFlowRate];
   %Maximum Mass Flux Thrust
   massFlux = massFlowRate/((pi/4)*(2*(innerRadius+distanceStep))^2);
   massFluxVec = [massFluxVec massFlux];
   %Steps and counters iteration
   timestep = distanceStep/burnRate;
   timeStepVec = [timeStepVec timestep];
   distanceStep = distanceStep + .000001;
   counter = counter + 1;
   %Mass iteration
   %propMass = propMass - massFlowRate*timestep;
end


%design pressure ratio
pressureRatio = ambPressure/meop;

%exit pressure 
exitPressure = pressureRatio*cPressureVec;

%exit mach number
[exitMachNumber] = flowisentropic(specificHeatRatio,pressureRatio,'pres');

%exit temp
[~,tempRatio] = flowisentropic(specificHeatRatio, exitMachNumber, 'mach');
exitTemp = tempRatio*stagTemp;

%local speed of sound
localSpeedOfSound = (propGasCoefficient*specificHeatRatio*exitTemp)^(1/2);

%exit Velocity
exitVelocity = localSpeedOfSound*exitMachNumber;

%exit Area
[~,~,~,~,areaRatio] = flowisentropic(specificHeatRatio, exitMachNumber, 'mach');
exitArea = throatArea * areaRatio;

%Exhaust Thrust
exhaustThrust = massFlowRate.*exitVelocity +(exitPressure - ambPressure).*exitArea;
maxThrust = max(exhaustThrust);
minThrust = min(exhaustThrust);
avgThrust = (maxThrust+minThrust)/2;

%Impulse
impulseTotal = trapz(timeStepVec,exhaustThrust);
propWeight = propMass*accelerationOfGravity;
impulseSpecific = impulseTotal/propWeight;

%average chamber pressure
avgChamberPressure = mean(cPressureVec);

%Rocket Motor Impulse Class
if impulseTotal<=288
	motorClass='Less than K';
elseif impulseTotal>288 & impulseTotal<=576
	motorClass='K';
elseif impulseTotal>576 & impulseTotal<=1151
	motorClass='L';
elseif impulseTotal>1151 & impulseTotal<=2302
	motorClass='M';
elseif impulseTotal>2302 & impulseTotal<=4604
	motorClass='N (Perfect!)';
elseif impulseTotal>4604 & impulseTotal<=9208
	motorClass='O';
elseif impulseTotal>9208 & impulseTotal<=18400
	motorClass='P';
elseif impulseTotal>18400 & impulseTotal<=36800
	motorClass='Q';
elseif impulseTotal>36800 & impulseTotal<=73700
	motorClass='R';
elseif impulseTotal>73700 & impulseTotal<=147000
	motorClass='S';
else
	motorClass='Greater than S';
end

%max mass flux
maxMassFlux = max(massFluxVec);

%Volumetric Loading Fraction
totalGrainVolume = (pi*(outerRadius^2)*grainStackLength)-(pi*(innerRadius^2)*grainStackLength);
volumetricLoadingFraction = totalGrainVolume/chamberVolume;

%Burn Time
burnTime = timeStepVec(end);

%Port to Throat ratio
ratioPortThroat = portArea/throatArea;

%Optimum area for perfect at MEOP
%rootA=(specificHeatRatio+1)/2;
%a=rootA^(1/(specificHeatRatio-1));
%b=pressureRatio^(1/specificHeatRatio);%exit pressure and chamber pressure need to be in atm
%d=((specificHeatRatio+1)/(specificHeatRatio-1));
%f=1-pressureRatio^((specificHeatRatio-1)/specificHeatRatio);
%c=sqrt(d*f);
optimumAreaMEOP = exitArea;

%Graphs
subplot(1,3,1)
plot(timeStepVec, exhaustThrust, 'r')
xlabel('time')
ylabel('Thrust')
title('Thrust v Time')
hold on
subplot(1,3,2)
plot(timeStepVec,cPressureVec, 'r')
xlabel('time')
ylabel('Chamber Pressure')
title('Chamber Pressure v Time')
hold on
subplot(1,3,3)
plot(timeStepVec, massFlowVec, 'r')
xlabel('time')
ylabel('Mass Flow')
title('Mass Flow Rate v Time')
hold on

display(throatArea)
display(portArea)
display(meop)
display(avgChamberPressure)
display(burnTime)
display(impulseTotal)
display(impulseSpecific)
display(maxThrust)
display(minThrust)
display(avgThrust)
display(maxMassFlux)%slugs*in^-2*s^-1
display(pressureRatio)
display(ratioPortThroat)
display(exitMachNumber)
display(exitVelocity)
display(motorClass)
display(volumetricLoadingFraction)
display(propWeight)
display(optimumAreaMEOP)
display(length(cPressureVec))

end
