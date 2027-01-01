# What we need to know about your part

Answer what you can. Write **"I do not know"** or **"guess"** where that is the truth: a guess that is marked is useful, a hidden one is dangerous.
A part is only as good as the loads it was made for. Everything you call a guess is listed as an estimate in our report.

**1. What is it for?**
What does the part do, and what happens to people if it breaks? What do you use today, and what is wrong with it?

**2. How much room is there?**
Send a STEP file of the space that the part may fill. Leave out everything that has to stay free: bolts, heads of screws, tools, hands, neighbours that move.

**3. Which faces have to stay?**
Holes, seats, flat faces that touch something. How exact do they have to be, and are they machined afterwards?

**4. Where is it held?**
Which faces are fixed to something else, and how: screwed on, or free to turn like a joint?

**5. What pushes, pulls and twists it?**
One line for every situation: normal use, the worst day, assembly, transport, misuse. For each: which face, how much, in which direction.

- Does it also come **from the other side**? Does it come **at an angle**? A light part can be strong in one direction and weak in all others.
- Do two of these happen **at the same moment**?
- Where does each number come from: measured, calculated, taken from a standard, guessed? Who stands behind it?

**6. How often?**
Once, a thousand times, millions of times? *We do not calculate yet how long a part lasts under loads that come and go. We need the number to tell you honestly what is missing.*

**7. Does it get hot or cold?**
Lowest and highest temperature. Where does the heat come in, and what cools it?

**8. Which metal?**
Which one, and in which state (heat treated, as printed)? If you are free to choose: what matters most, such as price, weight, rust or heat?

**9. How will it be made?**
Printed, milled or cast, and on which machine? What is the thinnest wall it can make? What finish does the surface get?

**10. What is the limit?**
How much lighter does it have to be to be worth it? How far may it bend? Which safety factor do you use, and does a rule or a standard ask for one?

---

**What you get back:** a closed part file, and two pages that say if it passes, by how much, which of your numbers were estimates, and what was not checked.
**What it is not:** a test. Everything is calculated. Fatigue, bolt preload, contact, buckling and vibration are not covered. Before a part carries people, somebody has to test it.

*For us:* `caldera new "name of the part"` writes a problem file with the same questions. `caldera check` names every blank that is left.
