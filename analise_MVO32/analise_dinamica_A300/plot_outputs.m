figure(3)
subplot(2,3,1)
plot(T,Y(:,1))
hold all
xlabel('t [s]')
ylabel('\gamma [deg]')

subplot(2,3,2)
plot(T,Y(:,2))
hold all
xlabel('t [s]')
ylabel('Thrust [N]')

subplot(2,3,3)
plot(T,Y(:,3))
hold all
xlabel('t [s]')
ylabel('Mach')

subplot(2,3,4)
plot(T,Y(:,4))
hold all
xlabel('t [s]')
ylabel('C_D')

subplot(2,3,5)
plot(T,Y(:,5))
hold all
xlabel('t [s]')
ylabel('C_L')

subplot(2,3,6)
plot(T,Y(:,6))
hold all
xlabel('t [s]')
ylabel('C_m')

