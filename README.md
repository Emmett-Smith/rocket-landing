# Landing a rocket on noisy sensors

**[Open it in your browser](https://emmett-smith.github.io/rocket-landing/web/)**. Nothing to install.

A booster falls from 5 km and has one chance to stop at a pad. It never knows its true position, speed or tilt. A Kalman filter written from scratch estimates them from a drifting motion sensor, GPS and a radar altimeter, and the rocket steers on that estimate.

Open [web/index.html](web/index.html) in a browser. No install, works offline.

For the larger 3D version with fuel-optimal guidance, see [rocket-sim](https://github.com/Emmett-Smith/rocket-sim).

![Landing burn](screenshots/burn.png)

## Result

4,500 flights on random numbers never used while tuning. Landing means under 4 m/s down, under 2 m/s sideways, under 6 degrees of tilt and within 20 m of the center.

| Condition | Kalman filter | Raw sensors |
| --- | ---: | ---: |
| Normal wind, 6 m/s (500 flights each) | **91%** (88-93) | 32% (28-36) |
| No wind | 100% | 37% |
| 9 m/s wind | 44% | 11% |
| 12 m/s wind | 0% | 0% |
| GPS lost below 300 m | 89% | 0% |
| GPS lost below 1500 m | 27% | 0% |
| Radar altimeter dead | 43% | 15% |
| Engine 15% weak | 75% | 39% |
| Engine nozzle stuck below 100 m | 0% | 0% |
| 14 m/s side gust below 200 m | 91% | 37% |

Given its exact position and tilt, the rocket still lands 91% of the time. So the filter costs almost nothing here, and the remaining failures come from wind and steering. The filter also knows how wrong it is: squared error over its own stated variance averages 6.0, and 6 is ideal.

![Error in tilt and the results table](screenshots/full.png)

![Fifty flights at once: orange steers on the filter, blue on raw sensors](screenshots/fifty.png)

## How it works

1. **Physics** (`sim.js`): position, rotation, fuel, thrust, drag, side force from the air, wind that changes with height, and gusts. 100 steps a second. At its lowest throttle the engine still pushes harder than the empty rocket weighs, so it cannot hover.
2. **Kalman filter**: 18 numbers (position, speed, tilt error, accelerometer bias, gyro bias, GPS drift). It adds up accelerations between GPS fixes, then corrects with each reading in proportion to how uncertain each side is. Readings more than six deviations off are thrown out.
3. **Guidance**: lights the engine when steady braking at 12 m/s² would just stop at the ground, then keeps braking at that rate.
4. **Steering**: at high speed a lean to the right pushes the rocket *left*, because air on the falling body beats the engine. The guidance adds up both and searches for the lean that gives the push it wants. Whatever push it cannot explain, it treats as wind and cancels.

## Bugs worth knowing about

- Early versions landed 0 of 24. The guidance ignored air on the body, so at high speed it steered away from the pad.
- The wind estimate first counted the engine nozzle's own side force as wind, which made the rocket swing. Counting the nozzle in the model fixed it.

## Limits

- Round-number vehicle, flat ground, no fuel slosh, bending, engine start-up failures or landing-leg physics.
- The filter is told the true noise levels. A real one has to estimate them.
- "Raw sensors" means the latest GPS fix carried forward, radar height, and an uncorrected gyro of the cheap kind. A better gyro would narrow the gap.
- Settings were tuned on seeds 1 to 40. A first large test (seeds 10,001 up) landed 86% with the filter in normal wind, but 0 of 150 with a weak engine, because the guidance never checked its own thrust. After fixing that, the results above were run once on new seeds (20,001 up).

## Run it

```bash
node --test tests/test.js
node montecarlo.js run 0 1 && node montecarlo.js merge   # every flight in the table, about 20 minutes on one core
```

Needs Node 18 or later and nothing else. `web/three.js` is [three.js](https://threejs.org) 0.188 (MIT license). Built with AI assistance.
