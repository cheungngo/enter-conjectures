"""Suite 083E (083EvA-083EvL): 12-Study Public-Database Longevity & Three-Arm Evidence-Resolved Suite (v11.0.0)."""

SUITE_083E_STUDIES = tuple(f"083Ev{chr(c)}" for c in range(ord("A"), ord("L") + 1))
__all__ = ["SUITE_083E_STUDIES"]
