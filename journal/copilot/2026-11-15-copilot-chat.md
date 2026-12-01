# GitHub Copilot Chat (VS Code) session 8ccf96a2-2f74-4994-9c90-88ee31f07ab2

Started 2026-11-15 21:03 (local time), in the minipill-model workspace. Saved from VS Code's local Copilot Chat history; the course journal script only collects Claude Code and Codex.

**Student:** how does @property work in this code

**Copilot:** I’ll look at the properties defined in the current `pk.py` file and explain how their getters and setters behave at the call sites.

*Copilot: Running `Get-Content 'C:\\Users\\clari\\.vscode\\extensions\\ms-python.vscode-pylance-2026....`*

*Copilot: Read src/minipill/pk.py, lines 1 to 240*

**Copilot:** In this file, the `@property` methods are computed views of a `Drug`, not extra values stored in the dataclass. I’m checking one nearby usage so I can show what attribute-style access looks like in this project.

**Student:** claude

**Copilot:** I’m GitHub Copilot. In `src/minipill/pk.py`, `@property` lets you use a method like a read-only attribute: Python runs the method when you access it, without parentheses.

For example, `drug.terminal_half_life_h` calls the `terminal_half_life_h` getter, which calculates `LN2 / self.terminal_rate` and returns the result. Inside that calculation, `self.terminal_rate` is itself another property access. You don’t write `drug.terminal_half_life_h()`.

These properties are computed from the `Drug` fields rather than stored separately. For instance, `n_compartments` derives its value from `k12`, and `clearance_L_per_h` multiplies `k10` by `V_L`. Since they have no setter, they aren’t intended to be assigned; `Drug` is also declared `frozen=True`.

**Student:** how does @property work in this code

**Copilot:** In `src/minipill/pk.py`, `@property` makes a method behave like an attribute: accessing `drug.terminal_half_life_h` runs its getter and returns a value, with no parentheses.

For example, the getter for `terminal_half_life_h` returns `LN2 / self.terminal_rate`. That access runs the `terminal_rate` property, which gets the last item from `disposition_rates`. So the values are calculated from the drug’s parameters when you access them; they aren’t stored as separate fields.

Properties here are read-only: there’s no setter, and `Drug` is frozen. A regular method would instead be called with parentheses, like `drug.some_method()`.
