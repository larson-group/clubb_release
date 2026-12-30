"""Small dashboard-runtime broker compatibility contract."""

# Bump this integer when the Dash source requires a new internal broker action
# or changes a broker response contract.  ``ensure_broker`` replaces an idle
# lower-version sidecar automatically and preserves an active one.
# Version 46 removes agent connections and browser handoffs.
BROKER_PROTOCOL_VERSION = 46
