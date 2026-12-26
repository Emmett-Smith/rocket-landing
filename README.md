# Stick the landing

A rocket booster falls from 60 km. It has one engine burn left, and a moving ship to stand on. The engine can't hover: even at its lowest it pushes harder than the booster weighs.

**[Open it](https://emmett-smith.github.io/rocket-landing/web/)**, or download and open [web/index.html](web/index.html). No install, works offline. Break things, fly it yourself, or watch 200 landings at once.

![Landing burn](screenshots/burn.png)

![Entry burn, 49 km up](screenshots/entry.png)

![Seconds before touchdown](screenshots/deck.png)

![Two hundred test landings at once](screenshots/many.png)

## Result

Settings were frozen, then flown on random numbers they had never seen: different wind, waves, sensor errors, fuel and air.

| Wind | Planner stands | Apollo-style formula stands |
| --- | ---: | ---: |
| None | **100%** (94-100) | 67% (54-77) |
| 4 m/s | **100%** (94-100) | 50% (38-62) |
| 8 m/s | **99%** (98-100) | 32% (26-39) |
| 11 m/s | **68%** (56-79) | 7% (3-16) |
| 14 m/s | **12%** (6-22) | 0% (0-6) |
| 17 m/s | **0%** (0-6) | 0% (0-6) |

| Broken, in 8 m/s wind | Planner stands |
| --- | ---: |
| One engine out in the entry burn | 93% (84-97) |
| GPS dies at 3 km | 82% (70-89) |
| No Kalman filter, raw sensors | 70% (57-80) |
| Fins freeze at 9 km | 68% (56-79) |
| Sudden 14 m/s gust at 300 m | 53% (41-65) |
| Sticky throttle | 30% (20-42) |
| A leg doesn't lock | 17% (9-28) |
| Engine never lights | 0% (0-6) |

300 flights for the planner at 8 m/s, 200 for the formula, 60 in the other rows. Brackets are the likely range (95%). When the engine never lit, all 60 fell in the sea and missed the ship.

The formula is the kind Apollo used to land on the Moon: a smooth curve in time for each direction. I tuned it for this job and gave it the same sense of wind. It loses because it can't see the engine's limits.

Nothing decides "landed" by rule. Legs are springs with a crushable core, sliding with friction on a rolling deck. The booster stays up or it doesn't.

![A leg that didn't lock](screenshots/tip.png)

## Does it fall like a real Falcon 9?

SpaceX showed booster speed and height on some webcasts. Between burns there is no engine, so speed depends only on gravity and drag. I fitted the drag from two flights (CRS-11 and Iridium 3), then predicted seven others from one starting speed and their height.

**Typical error 1.4%, worst flight 2.8%.**

Real boosters lit their landing engine 4.2 to 5.0 km up and slowed at about one g. The simulator lights at about 4.1 km.

## How it works

1. **Physics** (`sim.js`): full 3D rotation, 1976 standard atmosphere, drag from the real flights, body lift, grid fins, engine tilt, gas jets, wind, gusts, waves, crushable legs.
2. **Planner** (`planner.js`): twice a second it solves for a push at each of 21 moments that stops the booster on the deck within the engine's and lean's limits. "Never below 40%" makes this hard. [Açıkmeşe and Ploen (2007)](https://doi.org/10.2514/1.27553) showed how to turn it into a cone program. The solver is a barrier method with Newton steps, written from scratch. One solve takes about 5 ms.
3. **Leaning backwards**: at high speed, leaning right moves the booster left, because air on the tilted body beats the engine. Below roughly 130 m/s it flips. The planner's math carries that switch.
4. **Wind**: nothing measures it. The computer starts from a forecast that is a few m/s off and learns the rest from how far it gets pushed off each plan.
5. **Kalman filter**: 18 unknowns from a drifting motion sensor, GPS and a radar altimeter. Its squared error over its own stated variance averages 6.7, where 6 is ideal.
6. **Miss on purpose**: it aims beside the ship until the engine is confirmed running.

## Bugs worth knowing about

- An early version landed none. Each plan was free to ask for a different lean instantly, so the booster rocked trying to follow. Starting each plan from the lean it already has fixed most of it.
- Plans came out hundreds of meters wrong until the math allowed for the air feeling the *lean*, not the push.
- At low throttle the nozzle is weak. Asking for turns it couldn't stop made it swing. Capping them took practice flights from 92 of 100 to 33 of 33.

## Limits

- The booster is Falcon-sized, from public estimates, not SpaceX's numbers. Not connected with SpaceX.
- Side forces from the air and the legs are my own simple models. Only drag is checked against real flights.
- The drag check uses the webcast's own height. Real boosters also glide sideways, which it doesn't test.
- No fuel slosh, no bending. The sea is a few waves added together.
- The filter is told how good its sensors are. A real one has to work that out.
- Settings were tuned mostly in 8 and 11 m/s wind. It did worse in the final test at 11 m/s than in practice.
- I cut the number of test flights partway to save time, after seeing only the 8 m/s planner result. Flying by hand was changed later. Test flights come out identical.

## Run it

```bash
node --test tests/*.test.js                  # 18 tests, about 15 seconds
node data/fit.js                             # drag from the webcast numbers
node montecarlo.js run 0 1 && node montecarlo.js merge   # every test flight, about an hour on one core
```

Needs Node 18 or later. Webcast numbers: [shahar603/Telemetry-Data](https://github.com/shahar603/Telemetry-Data) (public domain). Drawing: [three.js](https://threejs.org) (MIT). Typeface: Instrument Sans (OFL). Accident facts: [Jason-3](https://spaceflightnow.com/2016/01/18/spacex-narrowly-misses-booster-landing-at-sea/), [CRS-16](https://spacenews.com/spacex-landing-mishap-wont-affect-upcoming-launches/), [Falcon Heavy](https://www.space.com/39690-elon-musk-explains-falcon-heavy-core-booster-crash.html). Built with AI assistance.
