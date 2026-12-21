/* MotorControl timing pin: marks the model step on a digital pin for a scope.
 *
 * Writes the port registers directly (R_PORTn->POSR / PORR), about 50 ns,
 * so the pin edges add almost nothing to the step time. digitalWrite() on the
 * R4 takes about 1-2 us.
 */
#include "MC_TimingPin.h"

#if !( defined(MATLAB_MEX_FILE) || defined(RSIM_PARAMETER_LOADING) || defined(RSIM_WITH_SL_SOLVER) )
#include "Arduino.h"

static R_PORT0_Type *mcTpPort(uint8_T pin, uint16_T *mask)
{
    bsp_io_port_pin_t p = g_pin_cfg[pin].pin;
    uint8_T portNo = (uint8_T)(((uint32_T)p >> 8) & 0xFFU);
    *mask = (uint16_T)(1U << ((uint32_T)p & 0xFFU));
    return (R_PORT0_Type *)((uint32_T)R_PORT0 + (uint32_T)portNo * ((uint32_T)R_PORT1 - (uint32_T)R_PORT0));
}

extern "C" void MC_TimingPin_Setup(uint8_T pin)
{
    if (pin >= PINS_COUNT) return;
    pinMode(pin, OUTPUT);
    digitalWrite(pin, LOW);
}

extern "C" void MC_TimingPin_Step(uint8_T pin, uint8_T mode)
{
    if (pin >= PINS_COUNT) return;
    uint16_T mask;
    R_PORT0_Type *port = mcTpPort(pin, &mask);
    if (mode == 0U) {
        port->POSR = mask;                       /* set high */
    } else if (mode == 1U) {
        port->PORR = mask;                       /* set low */
    } else {
        if (port->PODR & mask) port->PORR = mask; else port->POSR = mask;
    }
}

#endif
