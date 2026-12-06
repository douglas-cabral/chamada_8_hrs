figure(4)
subplot(3,3,1)
plot(T,Y(:,1))
hold on
xlabel('t [s]')
ylabel('\gamma [deg]')

subplot(3,3,2)
plot(T,Y(:,2))
hold on
xlabel('t [s]')
ylabel('Thrust [N]')

subplot(3,3,3)
plot(T,Y(:,3))
hold on
xlabel('t [s]')
ylabel('Mach')

subplot(3,3,4)
plot(T,Y(:,4))
hold on
xlabel('t [s]')
ylabel('C_D')

subplot(3,3,5)
plot(T,Y(:,5))
hold on
xlabel('t [s]')
ylabel('C_L')

subplot(3,3,6)
plot(T,Y(:,6))
hold on
xlabel('t [s]')
ylabel('C_m')

subplot(3,3,7)
plot(T,Y(:,7))
hold on
xlabel('t [s]')
ylabel('C_Y')

subplot(3,3,8)
plot(T,Y(:,8))
hold on
xlabel('t [s]')
ylabel('C_l')

subplot(3,3,9)
plot(T,Y(:,9))
hold on
xlabel('t [s]')
ylabel('C_n')