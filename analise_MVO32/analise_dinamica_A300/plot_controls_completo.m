figure
subplot(2,3,1)
plot(T,U(:,1)*100)
xlabel('t [s]')
ylabel('throttle [%]')

subplot(2,3,2)
plot(T,U(:,2))
xlabel('t [s]')
ylabel('i_t [deg]')

subplot(2,3,3)
plot(T,U(:,4))
xlabel('t [s]')
ylabel('\delta_a [deg]')

subplot(2,3,4)
plot(T,Y(:,2))
xlabel('t [s]')
ylabel('Thrust [N]')

subplot(2,3,5)
plot(T,U(:,3))
xlabel('t [s]')
ylabel('\delta_e [deg]')

subplot(2,3,6)
plot(T,U(:,5))
xlabel('t [s]')
ylabel('\delta_r [deg]')