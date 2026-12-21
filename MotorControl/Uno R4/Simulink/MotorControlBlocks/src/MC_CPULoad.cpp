/* MotorControl CPU load for Arduino Uno R4 Minima (Simulink Arduino target).
 *
 * The support package scheduler starts every base-rate step from SysTick:
 * SysTick_Handler pends PendSV, and PendSV runs the model step. SysTick counts
 * down from LOAD to 0 once per step, so at the end of the step
 *     used ticks = LOAD - VAL
 * is the time since the step was triggered (interrupt latency + model code +
 * any interrupts that ran meanwhile: encoder edges, USB, I2C). Divided by the
 * period (LOAD + 1) it is the CPU load of the step.
 *
 * Valid while the step is shorter than one period (no overrun) and the
 * scheduler uses a single SysTick period per step (periods up to 0.35 s at
 * 48 MHz). External mode upload (XCP) runs after the step and is not included.
 */
#include "MC_CPULoad.h"

#if !( defined(MATLAB_MEX_FILE) || defined(RSIM_PARAMETER_LOADING) || defined(RSIM_WITH_SL_SOLVER) )
#include "Arduino.h"

extern "C" void MC_CPU_Read(uint32_T *usedTicks, uint32_T *periodTicks)
{
    uint32_T load = SysTick->LOAD;
    uint32_T val = SysTick->VAL;
    *periodTicks = load + 1U;
    *usedTicks = load - val;
}

extern "C" uint32_T MC_CPU_ClockHz(void)
{
    return (uint32_T)SystemCoreClock;
}

#endif
