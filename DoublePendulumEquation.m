syms m1 m2 L1 L2 g
dy1dt = w1;
dy2dt = w2;






u = (m1+m2)*(sin(theta1-theta2)^2);
dy1dt =  (-sin(theta1-theta2)*(m2*L1*omega1^2*cos(theta1-theta2) + m2*L2*omega2^2) - (g*sin(theta1)*(m1-m2) - m2*sin(theta2)*cos(theta1-theta2)))/L1*u;
dy2dt =  (sin(theta1-theta2)*((m1+m2)*L1*omega1^2 + m2*L2*omega2^2*cos(theta1-theta2)) + g*(sin(theta1)*(m1+m2)*cos(theta1-theta2) - (m1+m2)*sin(theta2)))/L1*u;

[V,S] = odeToVectorField(dy1dt,dy2dt);