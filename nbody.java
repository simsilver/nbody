
final class NBodySystem {
	static final double PI = 3.141592653589793;
	static final double SOLAR_MASS = 4 * PI * PI;
	static final double DAYS_PER_YEAR = 365.24;
	private Body[] bodies;

	final class Body {

		public double x, y, z;
		public double vx, vy, vz;
		public double mass;

		public Body(double[] data){
			x = data[0];
			y = data[1];
			z = data[2];
			vx = data[3];
			vy = data[4];
			vz = data[5];
			mass = data[6];
		}
	}

	public NBodySystem(){
		bodies = new Body[]{
			new Body(body_data[0]),
				new Body(body_data[1]),
				new Body(body_data[2]),
				new Body(body_data[3]),
				new Body(body_data[4]),
		};
		offset_momentum(bodies);
	}

	static final double[][] body_data = {
		{ 0, 0, 0, 0, 0, 0, SOLAR_MASS },
		{ 4.84143144246472090e+00, -1.16032004402742839e+00, -1.03622044471123109e-01, 1.66007664274403694e-03 * DAYS_PER_YEAR, 7.69901118419740425e-03 * DAYS_PER_YEAR, -6.90460016972063023e-05 * DAYS_PER_YEAR, 9.54791938424326609e-04 * SOLAR_MASS },
		{ 8.34336671824457987e+00, 4.12479856412430479e+00, -4.03523417114321381e-01, -2.76742510726862411e-03 * DAYS_PER_YEAR, 4.99852801234917238e-03 * DAYS_PER_YEAR, 2.30417297573763929e-05 * DAYS_PER_YEAR, 2.85885980666130812e-04 * SOLAR_MASS },
		{ 1.28943695621391310e+01, -1.51111514016986312e+01, -2.23307578892655734e-01, 2.96460137564761618e-03 * DAYS_PER_YEAR, 2.37847173959480950e-03 * DAYS_PER_YEAR, -2.96589568540237556e-05 * DAYS_PER_YEAR, 4.36624404335156298e-05 * SOLAR_MASS },
		{ 1.53796971148509165e+01, -2.59193146099879641e+01, 1.79258772950371181e-01, 2.68067772490389322e-03 * DAYS_PER_YEAR, 1.62824170038242295e-03 * DAYS_PER_YEAR, -9.51592254519715870e-05 * DAYS_PER_YEAR, 5.15138902046611451e-05 * SOLAR_MASS },
	};

	public void advance(double dt) {
		for(int i=0; i < bodies.length; ++i) {
			Body iBody = bodies[i];
			for(int j=i+1; j < bodies.length; ++j) {
				double dx = iBody.x - bodies[j].x;
				double dy = iBody.y - bodies[j].y;
				double dz = iBody.z - bodies[j].z;

				double dSquared = dx * dx + dy * dy + dz * dz;
				double distance = Math.sqrt(dSquared);
				double mag = dt / (dSquared * distance);

				iBody.vx -= dx * bodies[j].mass * mag;
				iBody.vy -= dy * bodies[j].mass * mag;
				iBody.vz -= dz * bodies[j].mass * mag;

				bodies[j].vx += dx * iBody.mass * mag;
				bodies[j].vy += dy * iBody.mass * mag;
				bodies[j].vz += dz * iBody.mass * mag;
			}
		}

		for ( Body body : bodies) {
			body.x += dt * body.vx;
			body.y += dt * body.vy;
			body.z += dt * body.vz;
		}
	}

	public double energy(){
		double dx, dy, dz, distance;
		double e = 0.0;

		for (int i=0; i < bodies.length; ++i) {
			Body iBody = bodies[i];
			e += 0.5 * iBody.mass *
				( iBody.vx * iBody.vx
				  + iBody.vy * iBody.vy
				  + iBody.vz * iBody.vz );

			for (int j=i+1; j < bodies.length; ++j) {
				Body jBody = bodies[j];
				dx = iBody.x - jBody.x;
				dy = iBody.y - jBody.y;
				dz = iBody.z - jBody.z;

				distance = Math.sqrt(dx*dx + dy*dy + dz*dz);
				e -= (iBody.mass * jBody.mass) / distance;
			}
		}
		return e;
	}



	public void offset_momentum(Body[] bodies) {
		double px = 0.0, py = 0.0, pz = 0.0;
		for(int i=0; i < bodies.length; ++i) {
			px += bodies[i].vx * bodies[i].mass;
			py += bodies[i].vy * bodies[i].mass;
			pz += bodies[i].vz * bodies[i].mass;
		}

		bodies[0].vx = -px / SOLAR_MASS;
		bodies[0].vy = -py / SOLAR_MASS;
		bodies[0].vz = -pz / SOLAR_MASS;
	}
}

public final class nbody {
	public static void main(String[] args) {
		int n = Integer.parseInt(args[0]);

		long start = System.currentTimeMillis();
		NBodySystem bodies = new NBodySystem();
		for (int i=0; i<n; i++)
			bodies.advance(0.01);
		double energy = bodies.energy();
		long end = System.currentTimeMillis();
		System.out.printf("%.9f\n", energy);
		System.out.printf("timing: %d ms\n", (end - start));
	}
}
