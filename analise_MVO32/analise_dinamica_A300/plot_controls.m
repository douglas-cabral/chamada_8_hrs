figure(2)
subplot(2,2,1)
plot(T,U(:,1)*100)
hold all
xlabel('t [s]')
ylabel('Throttle [%]')

subplot(2,2,2)
plot(T,U(:,2))
hold all
xlabel('t [s]')
ylabel('i_t [deg]')

subplot(2,2,3)
plot(T,Y(:,2))
hold all
xlabel('t [s]')
ylabel('Thrust [N]')

subplot(2,2,4)
plot(T,U(:,3))
hold all
xlabel('t [s]')
ylabel('\delta_e [deg]')