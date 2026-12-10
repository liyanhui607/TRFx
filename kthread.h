#ifndef KTHREAD_H
#define KTHREAD_H

void kt_for(int n_threads, void (*func)(void *, long, int), void *data, long n);
void kt_pipeline(int n_threads, void *(*func)(void *, int, void *), void *shared_data, int n_steps);

#endif
