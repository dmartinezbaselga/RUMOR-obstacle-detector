geometry_msgs/Point center      # Central point [m]
geometry_msgs/Vector3 velocity  # Linear velocity [m/s]
float64 angular_vel             # Anagular velocity [rad/s]
float64 linear_vel             # Linear velocity [rad/s]
float64 radius                  # Radius with added margin [m]
float64 true_radius             # True measured radius [m]
float64 theta                   # Angle
int64 timesteps_static         # Number of timesteps the obstacle could be considered static (linear_vel < 0.05)
